//! Which CPU threads the solver runs on. On hybrid CPUs (performance and efficiency cores, e.g.
//! Intel 12th generation and later) the finite-volume solver is memory-bandwidth bound and is
//! fastest with one thread pinned to each performance core: unpinned threads wander onto the
//! slow efficiency cores and onto the second hardware thread of a core, which costs more than
//! it gives. [`pool`] and [`configure_global`] choose that setup automatically.
//!
//! * `FLUIDCRAFT_ALL_CORES=1` switches the automatic choice off: all logical CPUs, unpinned.
//! * `RAYON_NUM_THREADS` set by the user wins too: that many threads, no pinning, on every
//!   platform. A thread count set in the case goes before both.
//!
//! Only Windows is hybrid-aware ([`performance_cpus`] is `None` elsewhere); processor group 0
//! (the first 64 logical processors) is used.

use fluidcraft_case::numerics::FvNumerics;
use std::sync::OnceLock;

/// One core as `GetLogicalProcessorInformationEx` reports it: its efficiency class and the
/// logical processors (bit mask, processor group 0) it runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CoreInfo {
    pub efficiency_class: u8,
    pub mask: usize,
}

fn u16_at(b: &[u8], o: usize) -> Option<u16> {
    Some(u16::from_le_bytes(b.get(o..o + 2)?.try_into().ok()?))
}
fn u32_at(b: &[u8], o: usize) -> Option<u32> {
    Some(u32::from_le_bytes(b.get(o..o + 4)?.try_into().ok()?))
}

/// Parse the buffer `GetLogicalProcessorInformationEx(RelationProcessorCore)` fills: records of
/// variable length (Relationship u32, Size u32, then PROCESSOR_RELATIONSHIP: Flags u8,
/// EfficiencyClass u8, 20 reserved bytes, GroupCount u16, GROUP_AFFINITY[] of 16 bytes). Records
/// of other relationships and cores of other processor groups are skipped; a truncated or
/// malformed buffer ends the parse.
pub fn parse_cores(buf: &[u8]) -> Vec<CoreInfo> {
    let mut out = Vec::new();
    let mut off = 0usize;
    while off + 8 <= buf.len() {
        let (Some(rel), Some(size)) = (u32_at(buf, off), u32_at(buf, off + 4)) else { break };
        let size = size as usize;
        if size < 8 || off + size > buf.len() {
            break;
        }
        if rel == 0 && size >= 32 {
            let rec = &buf[off..off + size];
            let eff = rec[9];
            let groups = u16_at(rec, 30).unwrap_or(0) as usize;
            let word = std::mem::size_of::<usize>();
            for g in 0..groups {
                let o = 32 + g * 16;
                if o + 16 > rec.len() {
                    break;
                }
                let mut m = [0u8; 8];
                m[..word].copy_from_slice(&rec[o..o + word]);
                let mask = u64::from_le_bytes(m) as usize;
                let group = u16_at(rec, o + 8).unwrap_or(0);
                if group == 0 && mask != 0 {
                    out.push(CoreInfo { efficiency_class: eff, mask });
                }
            }
        }
        off += size;
    }
    out
}

/// The first logical processor of each core of the highest efficiency class, when the machine
/// has cores of more than one class (hybrid); None otherwise.
pub fn performance_cpus_of(cores: &[CoreInfo]) -> Option<Vec<usize>> {
    let top = cores.iter().map(|c| c.efficiency_class).max()?;
    if cores.iter().all(|c| c.efficiency_class == top) {
        return None;
    }
    let mut v: Vec<usize> = cores.iter().filter(|c| c.efficiency_class == top).map(|c| c.mask.trailing_zeros() as usize).collect();
    v.sort_unstable();
    v.dedup();
    Some(v)
}

#[cfg(windows)]
mod sys {
    extern "system" {
        pub fn GetLogicalProcessorInformationEx(relationship: u32, buffer: *mut u8, length: *mut u32) -> i32;
        pub fn GetCurrentThread() -> isize;
        pub fn SetThreadAffinityMask(thread: isize, mask: usize) -> usize;
    }
}

#[cfg(windows)]
fn read_cores() -> Vec<CoreInfo> {
    let mut len: u32 = 0;
    // SAFETY: the first call only reports the size needed (it fails with a null buffer)
    unsafe { sys::GetLogicalProcessorInformationEx(0, std::ptr::null_mut(), &mut len) };
    if len == 0 {
        return Vec::new();
    }
    let mut buf = vec![0u8; len as usize];
    // SAFETY: buf holds `len` bytes, as the size query asked
    let ok = unsafe { sys::GetLogicalProcessorInformationEx(0, buf.as_mut_ptr(), &mut len) };
    if ok == 0 {
        return Vec::new();
    }
    buf.truncate(len as usize);
    parse_cores(&buf)
}

/// The logical processors to run on, one per performance core, on a hybrid CPU (Windows); None
/// on other machines. Cached.
pub fn performance_cpus() -> Option<Vec<usize>> {
    static CPUS: OnceLock<Option<Vec<usize>>> = OnceLock::new();
    CPUS.get_or_init(|| {
        #[cfg(windows)]
        {
            performance_cpus_of(&read_cores())
        }
        #[cfg(not(windows))]
        {
            None
        }
    })
    .clone()
}

/// Pin the calling thread to logical processor `cpu` (Windows; no-op elsewhere).
pub fn pin_current_thread(cpu: usize) {
    #[cfg(windows)]
    if cpu < usize::BITS as usize {
        // SAFETY: plain Win32 calls on the current thread
        unsafe { sys::SetThreadAffinityMask(sys::GetCurrentThread(), 1usize << cpu) };
    }
    #[cfg(not(windows))]
    let _ = cpu;
}

/// Whether the automatic choice is off: `FLUIDCRAFT_ALL_CORES=1`, or the user set `RAYON_NUM_THREADS`.
fn automatic_off() -> bool {
    std::env::var("FLUIDCRAFT_ALL_CORES").is_ok_and(|v| v == "1") || std::env::var_os("RAYON_NUM_THREADS").is_some()
}

/// The performance cores to use, unless the automatic choice is off.
fn auto_cpus() -> Option<Vec<usize>> {
    if automatic_off() {
        None
    } else {
        performance_cpus()
    }
}

/// Whether the automatic choice pins threads to performance cores on this machine and run.
pub fn automatic_pinning() -> bool {
    auto_cpus().is_some()
}

/// How many threads the automatic choice uses: one per performance core on a hybrid CPU, else
/// `RAYON_NUM_THREADS` when it is set, else all the logical processors.
pub fn auto_threads() -> usize {
    auto_cpus().map(|v| v.len()).unwrap_or_else(|| FvNumerics::automatic_threads(0))
}

/// A rayon pool. `threads` None: one thread per performance core, each pinned, on a hybrid CPU
/// (see the module docs for the ways to switch that off), else a plain pool of
/// [`FvNumerics::automatic_threads`]. `threads` Some(n): a plain pool of n threads.
pub fn pool(threads: Option<usize>, name: &str) -> Result<rayon::ThreadPool, rayon::ThreadPoolBuildError> {
    pool_leaving(threads, name, 0)
}

/// [`pool`] that leaves `leave_free` cores unused when the threads are automatic (dropped from the
/// end of the performance cores, at least one is kept; the plain pool takes the count less
/// `leave_free`, at least 1, but `RAYON_NUM_THREADS` as it is).
pub fn pool_leaving(threads: Option<usize>, name: &str, leave_free: usize) -> Result<rayon::ThreadPool, rayon::ThreadPoolBuildError> {
    let name = name.to_string();
    let b = rayon::ThreadPoolBuilder::new().thread_name(move |i| format!("{name}-{i}"));
    match (threads, auto_cpus()) {
        (None, Some(mut cpus)) => {
            cpus.truncate(cpus.len().saturating_sub(leave_free).max(1));
            b.num_threads(cpus.len()).start_handler(move |i| pin_current_thread(cpus[i])).build()
        }
        (Some(n), _) => b.num_threads(n.max(1)).build(),
        (None, None) => b.num_threads(FvNumerics::automatic_threads(leave_free)).build(),
    }
}

/// The mesh size from which a run takes more than one thread ([`threads_for_cells`]).
///
/// The solver's loops run on a fixed team of threads that stays awake between loops
/// ([`crate::team`]), so extra threads pay from small meshes on. Measured 2026-12-21 on a
/// lid-driven cavity (ms per SIMPLEC iteration on 1/2/4/8 threads, i9-13900F under WSL):
/// 16,384 cells 14.2/10.4/8.7/8.7, 65,536 cells 63.2/42.3/31.9/30.1, 262,144 cells
/// 373/233/173/154. With the general thread pool before it, every loop woke sleeping threads,
/// and the best was 2 threads at 16,384 cells (8 were 2.2 times slower than 2).
pub const CELLS_FOR_THREADS: usize = 8_192;

/// Below [`TEAM_THREADS`] threads, one thread for every this many cells.
pub const CELLS_PER_THREAD: usize = 2_048;

/// The threads a mesh of 16,384 cells and more takes; more only from 16 million cells, one more
/// for each doubling (threads beyond 8 are not measured on meshes smaller than that).
pub const TEAM_THREADS: usize = 8;

/// The automatic number of threads for a mesh of `cells` cells when `available` threads could
/// run: 1 below [`CELLS_FOR_THREADS`], then one per [`CELLS_PER_THREAD`] cells up to
/// [`TEAM_THREADS`] (4 at 8,192 cells, 8 from 16,384), and one more for each doubling past
/// 4 million cells (9 at 8 million), at most `available`.
pub fn threads_for_cells(cells: usize, available: usize) -> usize {
    let want = if cells < CELLS_FOR_THREADS {
        1
    } else {
        let growth = if cells >= 32_768 { 1 + (cells / 32_768).ilog2() as usize } else { 1 };
        (cells / CELLS_PER_THREAD).min(TEAM_THREADS).max(growth)
    };
    want.clamp(1, available.max(1))
}

/// A pool for a run of `cells` cells whose threads are automatic, when it should run on fewer
/// threads than [`pool_leaving`] with `leave_free` would give ([`threads_for_cells`]); None when
/// that pool is the right size, or the threads are not automatic (`RAYON_NUM_THREADS` is set). On
/// a hybrid CPU the threads are pinned to the first performance cores.
pub fn pool_for_cells_leaving(cells: usize, name: &str, leave_free: usize) -> Option<rayon::ThreadPool> {
    if FvNumerics::env_threads().is_some() {
        return None;
    }
    let have = match auto_cpus() {
        Some(cpus) => cpus.len().saturating_sub(leave_free).max(1),
        None => FvNumerics::automatic_threads(leave_free),
    };
    let want = threads_for_cells(cells, have);
    if want >= have {
        return None;
    }
    let name = name.to_string();
    let b = rayon::ThreadPoolBuilder::new().num_threads(want).thread_name(move |i| format!("{name}-{i}"));
    match auto_cpus() {
        Some(mut cpus) if cpus.len() >= want => {
            cpus.truncate(want);
            b.start_handler(move |i| pin_current_thread(cpus[i])).build().ok()
        }
        _ => b.build().ok(),
    }
}

/// Like [`pool`] for the whole of rayon's global pool (the examples); returns the number of
/// threads when it pinned them to the performance cores, else None (rayon's default pool).
pub fn configure_global() -> Option<usize> {
    let cpus = auto_cpus()?;
    let n = cpus.len();
    rayon::ThreadPoolBuilder::new().num_threads(n).start_handler(move |i| pin_current_thread(cpus[i])).build_global().ok()?;
    Some(n)
}

/// One line saying which threads the global pool uses, after [`configure_global`].
pub fn describe_global(pinned: Option<usize>) -> String {
    match pinned {
        Some(n) => format!("threads: {n}, one per performance core (pinned)"),
        None => format!("threads: {} (rayon default)", rayon::current_num_threads()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(rel: u32, eff: u8, groups: &[(usize, u16)]) -> Vec<u8> {
        let size = 32 + 16 * groups.len();
        let mut r = vec![0u8; size];
        r[0..4].copy_from_slice(&rel.to_le_bytes());
        r[4..8].copy_from_slice(&(size as u32).to_le_bytes());
        r[8] = 1;
        r[9] = eff;
        r[30..32].copy_from_slice(&(groups.len() as u16).to_le_bytes());
        for (i, (mask, g)) in groups.iter().enumerate() {
            let o = 32 + 16 * i;
            r[o..o + 8].copy_from_slice(&(*mask as u64).to_le_bytes()[..8]);
            r[o + 8..o + 10].copy_from_slice(&g.to_le_bytes());
        }
        r
    }

    #[test]
    fn small_meshes_get_few_threads() {
        assert_eq!(threads_for_cells(4096, 32), 1);
        assert_eq!(threads_for_cells(8191, 32), 1);
        assert_eq!(threads_for_cells(8192, 32), 4);
        assert_eq!(threads_for_cells(16_384, 32), 8);
        assert_eq!(threads_for_cells(262_144, 32), 8);
        assert_eq!(threads_for_cells(4_194_304, 32), 8);
        assert_eq!(threads_for_cells(8_388_608, 32), 9);
        assert_eq!(threads_for_cells(16_384, 4), 4);
        assert_eq!(threads_for_cells(1_700_000, 0), 1);
    }

    #[test]
    fn hybrid_machine_gives_first_thread_of_each_p_core() {
        // 2 P-cores with 2 threads (cpus 0,1 and 2,3), 2 E-cores (cpus 4 and 5), class 1 = P
        let mut buf = Vec::new();
        buf.extend(record(0, 1, &[(0b0011, 0)]));
        buf.extend(record(0, 1, &[(0b1100, 0)]));
        buf.extend(record(0, 0, &[(0b01_0000, 0)]));
        buf.extend(record(0, 0, &[(0b10_0000, 0)]));
        let cores = parse_cores(&buf);
        assert_eq!(cores.len(), 4);
        assert_eq!(performance_cpus_of(&cores), Some(vec![0, 2]));
    }

    #[test]
    fn non_hybrid_machine_gives_none() {
        let mut buf = Vec::new();
        buf.extend(record(0, 0, &[(0b0011, 0)]));
        buf.extend(record(0, 0, &[(0b1100, 0)]));
        assert_eq!(performance_cpus_of(&parse_cores(&buf)), None);
        assert_eq!(performance_cpus_of(&[]), None);
    }

    #[test]
    fn other_groups_and_relations_and_truncation_are_skipped() {
        let mut buf = Vec::new();
        buf.extend(record(2, 1, &[(0b1, 0)])); // not a core relation
        buf.extend(record(0, 1, &[(0b100, 0)]));
        buf.extend(record(0, 1, &[(0b1, 1)])); // group 1
        buf.extend(record(0, 0, &[(0b1000, 0)]));
        let full = parse_cores(&buf);
        assert_eq!(performance_cpus_of(&full), Some(vec![2]));
        buf.truncate(buf.len() - 5);
        assert_eq!(parse_cores(&buf).len(), 1);
    }

    #[test]
    fn pool_has_the_asked_threads() {
        assert_eq!(pool(Some(3), "t").unwrap().current_num_threads(), 3);
        assert!(auto_threads() >= 1);
    }
}

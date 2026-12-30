//! A fixed team of threads for the solver's hot loops.
//!
//! A rayon loop is a fork–join of its own: idle workers spin, yield and then sleep on a futex, and
//! every loop wakes them again and splits its range afresh by work stealing. On meshes of tens of
//! thousands of cells an iteration runs hundreds of such loops, each worth tens of microseconds,
//! and waking the pool costs about as much as the work (measured 2026-12-20: 4 threads were no
//! faster than 1 at 16 k cells and 8 threads 2.4 times slower on a 16-core PC).
//!
//! A team keeps `P` threads (the caller and `P − 1` helpers) for the life of the solving thread.
//! Between loops the helpers watch an epoch counter for a while before they park, so a loop
//! that follows another one starts without a wake-up. A thread that waits soon lets other threads
//! have its core between two looks ([`watch`]): when something else runs on the computer, such as
//! a second case, what it waits for may be a thread that needs that very core. Work is cut into parts that are given out
//! statically (thread `t` takes a fixed contiguous range of parts), so a thread keeps the same cells
//! from one loop to the next, and nothing is stolen. Each part is computed by the same code as
//! before; sums add the parts' partial sums in part order. Results are therefore the same to the
//! bit on any number of threads, and the same as the rayon loops they replace.
//!
//! The team's size is the current rayon pool's (`rayon::current_num_threads`), so the run's
//! automatic thread choice ([`crate::cores::threads_for_cells`]) and `RAYON_NUM_THREADS` apply.

use std::cell::{RefCell, UnsafeCell};
use std::mem::MaybeUninit;
use std::rc::Rc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

/// How long a waiting thread keeps its core to itself: about the gap to the next loop of an
/// iteration. (It was 16,384 turns of a loop, some 0.5 ms on processors of late, and two runs at
/// the same time each took 60 times as long over their short loops, not twice.)
const ALONE: Duration = Duration::from_micros(5);
/// How long a helper waits for the next loop before it parks.
const AWAKE: Duration = Duration::from_micros(200);

type Job = *const (dyn Fn(usize) + Sync);

/// The helpers' threads are named this and their number.
const HELPER: &str = "fv-team-";

struct Shared {
    size: usize,
    epoch: AtomicUsize,
    done: AtomicUsize,
    stop: AtomicBool,
    panicked: AtomicBool,
    /// What a helper panicked with, for the caller.
    fault: Mutex<Option<Box<dyn std::any::Any + Send>>>,
    sleepers: AtomicUsize,
    job: UnsafeCell<Option<Job>>,
    lock: Mutex<()>,
    wake: Condvar,
}

// The job pointer is written by the caller before it publishes a new epoch (release) and read by
// the helpers after they see it (acquire); the caller waits for every helper before the closure it
// points to goes out of scope.
unsafe impl Sync for Shared {}
unsafe impl Send for Shared {}

/// A fixed team of threads (see the module).
pub struct Team {
    shared: Arc<Shared>,
    helpers: Vec<JoinHandle<()>>,
}

thread_local! {
    static TEAM: RefCell<Option<Rc<Team>>> = const { RefCell::new(None) };
    static INSIDE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

impl Team {
    fn new(size: usize) -> Team {
        let shared = Arc::new(Shared {
            size,
            epoch: AtomicUsize::new(0),
            done: AtomicUsize::new(0),
            stop: AtomicBool::new(false),
            panicked: AtomicBool::new(false),
            fault: Mutex::new(None),
            sleepers: AtomicUsize::new(0),
            job: UnsafeCell::new(None),
            lock: Mutex::new(()),
            wake: Condvar::new(),
        });
        let helpers = (1..size)
            .map(|t| {
                let s = shared.clone();
                std::thread::Builder::new().name(format!("{HELPER}{t}")).spawn(move || helper(&s, t)).expect("a team thread")
            })
            .collect();
        Team { shared, helpers }
    }

    /// The number of threads, the caller's included.
    pub fn size(&self) -> usize {
        self.shared.size
    }

    /// Run `f(t)` on every thread `t` of the team (the caller is thread 0) and wait for all.
    fn run(&self, f: &(dyn Fn(usize) + Sync)) {
        let s = &*self.shared;
        // SAFETY: no helper reads the job until the epoch below changes, and the previous job's
        // readers have all finished (the caller waited for them).
        let erased: Job = unsafe { std::mem::transmute::<&(dyn Fn(usize) + Sync), Job>(f) };
        unsafe { *s.job.get() = Some(erased) };
        s.done.store(0, Ordering::Relaxed);
        s.epoch.fetch_add(1, Ordering::SeqCst);
        if s.sleepers.load(Ordering::SeqCst) > 0 {
            let _g = s.lock.lock().unwrap_or_else(|e| e.into_inner());
            s.wake.notify_all();
        }
        let mine = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| f(0)));
        watch(Duration::MAX, || s.done.load(Ordering::Acquire) == s.size - 1);
        // a panic goes on to whoever runs the loop, as it was, also one of a helper
        let theirs = if s.panicked.swap(false, Ordering::AcqRel) { s.fault.lock().unwrap_or_else(|e| e.into_inner()).take() } else { None };
        if let Some(p) = mine.err().or(theirs) {
            std::panic::resume_unwind(p);
        }
    }
}

impl Drop for Team {
    fn drop(&mut self) {
        let s = &*self.shared;
        s.stop.store(true, Ordering::SeqCst);
        s.epoch.fetch_add(1, Ordering::SeqCst);
        {
            let _g = s.lock.lock().unwrap_or_else(|e| e.into_inner());
            s.wake.notify_all();
        }
        for h in self.helpers.drain(..) {
            let _ = h.join();
        }
    }
}

/// Wait until `ready`, for `long` at most; whether it is. The first microseconds the thread looks
/// all the time, after that it offers its core to other threads between two looks, which costs next
/// to nothing where there are none.
fn watch(long: Duration, ready: impl Fn() -> bool) -> bool {
    const LOOKS: usize = 32;
    for _ in 0..LOOKS {
        if ready() {
            return true;
        }
        std::hint::spin_loop();
    }
    let start = Instant::now();
    loop {
        let waited = start.elapsed();
        if waited > long {
            return ready();
        }
        if waited > ALONE {
            std::thread::yield_now();
            if ready() {
                return true;
            }
            continue;
        }
        for _ in 0..LOOKS {
            if ready() {
                return true;
            }
            std::hint::spin_loop();
        }
    }
}

fn helper(s: &Shared, t: usize) {
    INSIDE.with(|i| i.set(true));
    let mut seen = 0usize;
    loop {
        if !watch(AWAKE, || s.epoch.load(Ordering::Acquire) != seen) {
            let mut g = s.lock.lock().unwrap_or_else(|e| e.into_inner());
            s.sleepers.fetch_add(1, Ordering::SeqCst);
            while s.epoch.load(Ordering::SeqCst) == seen {
                g = s.wake.wait(g).unwrap_or_else(|e| e.into_inner());
            }
            s.sleepers.fetch_sub(1, Ordering::SeqCst);
        }
        seen = s.epoch.load(Ordering::Acquire);
        if s.stop.load(Ordering::Acquire) {
            return;
        }
        // SAFETY: published before the epoch this thread has just seen; alive until `done`.
        let job = unsafe { (*s.job.get()).expect("a job") };
        let f: &(dyn Fn(usize) + Sync) = unsafe { &*job };
        if let Err(p) = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| f(t))) {
            *s.fault.lock().unwrap_or_else(|e| e.into_inner()) = Some(p);
            s.panicked.store(true, Ordering::Release);
        }
        s.done.fetch_add(1, Ordering::Release);
    }
}

/// Whether the calling thread is a helper of a team: a panic of one goes on to the thread that runs the loop.
pub fn on_helper() -> bool {
    std::thread::current().name().is_some_and(|n| n.starts_with(HELPER))
}

/// The team of the calling thread, sized to its rayon pool; None for a pool of one thread, or
/// inside a team loop (a nested loop runs on its caller alone).
fn current() -> Option<Rc<Team>> {
    if INSIDE.with(|i| i.get()) {
        return None;
    }
    let want = rayon::current_num_threads();
    if want <= 1 {
        return None;
    }
    TEAM.with(|t| {
        let mut t = t.borrow_mut();
        if t.as_ref().is_none_or(|team| team.size() != want) {
            *t = None;
            *t = Some(Rc::new(Team::new(want)));
        }
        t.clone()
    })
}

/// The threads a loop of `parts` parts would run on: the team's size, or 1.
pub fn threads() -> usize {
    current().map_or(1, |t| t.size())
}

/// `f(p)` for every part `p` in `0..parts`, thread `t` of `P` taking the contiguous parts
/// `t·parts/P .. (t+1)·parts/P`. Parts must be independent of each other.
pub fn for_parts(parts: usize, f: impl Fn(usize) + Sync) {
    let team = if parts > 1 { current() } else { None };
    match team {
        None => (0..parts).for_each(f),
        Some(team) => {
            let n = team.size();
            team.run(&|t: usize| {
                let (a, b) = (t * parts / n, (t + 1) * parts / n);
                // restored on unwind too, so a caught panic leaves this thread's team usable
                struct Restore(bool);
                impl Drop for Restore {
                    fn drop(&mut self) {
                        INSIDE.with(|i| i.set(self.0));
                    }
                }
                let _restore = Restore(INSIDE.with(|i| i.replace(true)));
                (a..b).for_each(&f);
            });
        }
    }
}

/// A slice that parts write to disjoint pieces of.
struct Shard<T>(*mut T, usize);
unsafe impl<T: Send> Sync for Shard<T> {}
impl<T> Shard<T> {
    /// The piece `a..b`. SAFETY: no two live pieces overlap.
    #[allow(clippy::mut_from_ref)]
    unsafe fn piece(&self, a: usize, b: usize) -> &mut [T] {
        debug_assert!(a <= b && b <= self.1);
        std::slice::from_raw_parts_mut(self.0.add(a), b - a)
    }
}

/// `f(k, chunk_k)` for the chunks of `chunk` entries of `y` (the last one shorter): the same
/// chunks as `y.par_chunks_mut(chunk).enumerate()`.
pub fn chunks_mut<T: Send>(y: &mut [T], chunk: usize, f: impl Fn(usize, &mut [T]) + Sync) {
    let n = y.len();
    let parts = n.div_ceil(chunk.max(1));
    let shard = Shard(y.as_mut_ptr(), n);
    for_parts(parts, |k| {
        let a = k * chunk;
        // SAFETY: the chunks are disjoint.
        f(k, unsafe { shard.piece(a, (a + chunk).min(n)) })
    });
}

/// `f(k, a_k, b_k)` for the matching chunks of `chunk` entries of two slices of equal length.
pub fn chunks2_mut<A: Send, B: Send>(a: &mut [A], b: &mut [B], chunk: usize, f: impl Fn(usize, &mut [A], &mut [B]) + Sync) {
    let n = a.len();
    assert_eq!(n, b.len());
    let chunk = chunk.max(1);
    let (sa, sb) = (Shard(a.as_mut_ptr(), n), Shard(b.as_mut_ptr(), n));
    for_parts(n.div_ceil(chunk), |k| {
        let (lo, hi) = (k * chunk, ((k + 1) * chunk).min(n));
        // SAFETY: the chunks are disjoint.
        f(k, unsafe { sa.piece(lo, hi) }, unsafe { sb.piece(lo, hi) })
    });
}

/// `(0..n).map(f).collect()`, in parts of at least `min_len` entries.
pub fn map<T: Send>(n: usize, min_len: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let mut out: Vec<T> = Vec::with_capacity(n);
    {
        let spare: &mut [MaybeUninit<T>] = &mut out.spare_capacity_mut()[..n];
        chunks_mut(spare, min_len.max(1), |k, piece| {
            let a = k * min_len.max(1);
            for (j, slot) in piece.iter_mut().enumerate() {
                slot.write(f(a + j));
            }
        });
    }
    // SAFETY: every entry 0..n was written above (a panic in `f` propagates before this).
    unsafe { out.set_len(n) };
    out
}

/// Σ over the chunks of `chunk` entries of `0..n` of `f(range)`, added in chunk order: the same
/// sum as a serial loop over the chunks' partial sums.
pub fn sum_chunks(n: usize, chunk: usize, f: impl Fn(std::ops::Range<usize>) -> f64 + Sync) -> f64 {
    let chunk = chunk.max(1);
    let parts = n.div_ceil(chunk);
    let partial = map(parts, 1, |k| f(k * chunk..((k + 1) * chunk).min(n)));
    partial.iter().sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_caught_panic_on_the_caller_keeps_the_team() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        pool.install(|| {
            assert_eq!(threads(), 2);
            let r = std::panic::catch_unwind(|| {
                for_parts(2, |p| {
                    if p == 0 {
                        panic!("part 0");
                    }
                })
            });
            assert!(r.is_err());
            assert_eq!(threads(), 2);
        });
    }

    #[test]
    fn a_team_gives_the_serial_answer_on_any_number_of_threads() {
        let n = 100_003;
        let x: Vec<f64> = (0..n).map(|i| (i as f64 * 0.37).sin()).collect();
        let serial: f64 = x.chunks(4096).map(|c| c.iter().map(|v| v * v).sum::<f64>()).collect::<Vec<_>>().iter().sum();
        for k in [1, 2, 3, 4, 7] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(k).build().unwrap();
            pool.install(|| {
                for _ in 0..50 {
                    let s = sum_chunks(n, 4096, |r| x[r].iter().map(|v| v * v).sum::<f64>());
                    assert_eq!(s.to_bits(), serial.to_bits(), "{k} threads");
                    let y = map(n, 1000, |i| x[i] * 2.0);
                    assert!(y.iter().zip(&x).all(|(a, b)| *a == 2.0 * b));
                    let mut z = vec![0.0; n];
                    chunks_mut(&mut z, 777, |k, c| c.iter_mut().enumerate().for_each(|(j, v)| *v = (k * 777 + j) as f64));
                    assert!(z.iter().enumerate().all(|(i, v)| *v == i as f64));
                }
            });
        }
    }

    #[test]
    fn a_nested_loop_runs_on_its_caller() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        pool.install(|| {
            let total = AtomicUsize::new(0);
            for_parts(6, |_| {
                for_parts(4, |_| {
                    total.fetch_add(1, Ordering::Relaxed);
                });
            });
            assert_eq!(total.load(Ordering::Relaxed), 24);
        });
    }

    #[test]
    fn a_panic_in_a_helper_reaches_the_caller() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        pool.install(|| {
            let r = std::panic::catch_unwind(|| for_parts(2, |p| assert!(p == 0 || !on_helper(), "part {p}")));
            assert_eq!(r.unwrap_err().downcast_ref::<String>().map(String::as_str), Some("part 1"));
            // the team still works afterwards, also after every one of its threads panicked
            let works = || assert_eq!(sum_chunks(10, 1, |r| r.start as f64), 45.0);
            works();
            assert!(std::panic::catch_unwind(|| for_parts(2, |p| panic!("part {p}"))).is_err());
            works();
        });
    }
}

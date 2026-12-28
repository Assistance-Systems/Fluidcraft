// SPDX-License-Identifier: AGPL-3.0-or-later
//! The computer's memory: how much of it this program holds and how much is left, to turn down
//! work that cannot fit before it is started.
//!
//! A program that takes more memory than there is gets no error it could show: the allocation ends
//! it, or on Linux the system does, and every open case goes with it. So what a grid takes is
//! worked out first and held against what is left.

/// What is left of the computer's memory, bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Left {
    /// RAM, with what the system fills it with only to be faster (its file cache).
    pub ram: u64,
    /// RAM and swap space (the page file on Windows) together: no program gets more than this.
    pub all: u64,
}

/// How something that takes memory fits in what is left.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fit {
    /// In RAM.
    Ram,
    /// Only with the swap space on the disk, which is many times slower.
    Swap,
    /// Not at all.
    No,
}

impl Left {
    /// What is left now, with what this program holds counted as left: a run that is started takes
    /// the place of the one before it. `None` where the system does not tell (others than Linux,
    /// macOS and Windows).
    pub fn now() -> Option<Left> {
        let left = system()?;
        let own = held().unwrap_or(0);
        Some(Left { ram: left.ram.saturating_add(own), all: left.all.saturating_add(own) })
    }

    pub fn fit(&self, need: u64) -> Fit {
        if need <= self.ram {
            Fit::Ram
        } else if need <= self.all {
            Fit::Swap
        } else {
            Fit::No
        }
    }
}

/// "850 MB", "12.3 GB", "4,100 GB".
pub fn size(bytes: u64) -> String {
    let gb = bytes as f64 / 1e9;
    if gb < 1.0 {
        format!("{:.0} MB", bytes as f64 / 1e6)
    } else if gb < 100.0 {
        format!("{gb:.1} GB")
    } else if gb < 1e4 {
        format!("{gb:.0} GB")
    } else {
        format!("{:.0} TB", gb / 1e3)
    }
}

/// The memory this process holds in RAM (its resident set, or working set on Windows), bytes: what a
/// run costs the machine, as STAR-CCM+'s memory report and Fluent's system resource usage tell it.
/// `None` where it cannot be read (other systems than Linux, macOS and Windows).
pub fn held() -> Option<u64> {
    #[cfg(target_os = "linux")]
    {
        field(&std::fs::read_to_string("/proc/self/status").ok()?, "VmRSS:")
    }
    #[cfg(windows)]
    {
        windows::working_set()
    }
    #[cfg(target_os = "macos")]
    {
        macos::resident()
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos", windows)))]
    {
        None
    }
}

fn system() -> Option<Left> {
    #[cfg(target_os = "linux")]
    {
        from_meminfo(&std::fs::read_to_string("/proc/meminfo").ok()?)
    }
    #[cfg(windows)]
    {
        windows::left()
    }
    #[cfg(target_os = "macos")]
    {
        macos::left()
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos", windows)))]
    {
        None
    }
}

/// What is left as `/proc/meminfo` tells it.
#[cfg(any(target_os = "linux", test))]
fn from_meminfo(text: &str) -> Option<Left> {
    let ram = field(text, "MemAvailable:")?;
    Some(Left { ram, all: ram + field(text, "SwapFree:").unwrap_or(0) })
}

/// The bytes of a line "name:  1234 kB" of a file under `/proc`.
#[cfg(any(target_os = "linux", test))]
fn field(text: &str, name: &str) -> Option<u64> {
    let kb = text.lines().find_map(|l| l.strip_prefix(name))?.trim().trim_end_matches("kB").trim();
    kb.parse::<u64>().ok()?.checked_mul(1024)
}

#[cfg(windows)]
mod windows {
    use super::Left;

    /// PROCESS_MEMORY_COUNTERS of the Win32 API (psapi.h).
    #[repr(C)]
    #[derive(Default)]
    #[allow(dead_code)]
    struct Counters {
        cb: u32,
        page_fault_count: u32,
        peak_working_set_size: usize,
        working_set_size: usize,
        quota_peak_paged_pool_usage: usize,
        quota_paged_pool_usage: usize,
        quota_peak_non_paged_pool_usage: usize,
        quota_non_paged_pool_usage: usize,
        pagefile_usage: usize,
        peak_pagefile_usage: usize,
    }

    /// MEMORYSTATUSEX of the Win32 API (sysinfoapi.h).
    #[repr(C)]
    #[derive(Default)]
    #[allow(dead_code)]
    struct Status {
        length: u32,
        memory_load: u32,
        total_phys: u64,
        avail_phys: u64,
        total_page_file: u64,
        avail_page_file: u64,
        total_virtual: u64,
        avail_virtual: u64,
        avail_extended_virtual: u64,
    }

    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GetCurrentProcess() -> *mut std::ffi::c_void;
        fn K32GetProcessMemoryInfo(process: *mut std::ffi::c_void, counters: *mut Counters, cb: u32) -> i32;
        fn GlobalMemoryStatusEx(status: *mut Status) -> i32;
    }

    /// The working set of this process.
    pub fn working_set() -> Option<u64> {
        let mut c = Counters { cb: std::mem::size_of::<Counters>() as u32, ..Default::default() };
        // SAFETY: GetCurrentProcess gives a pseudo handle that needs no closing, and `c` is a
        // PROCESS_MEMORY_COUNTERS of the size passed
        let ok = unsafe { K32GetProcessMemoryInfo(GetCurrentProcess(), &mut c, c.cb) };
        (ok != 0).then_some(c.working_set_size as u64)
    }

    /// The free RAM, and what a program can still take of RAM and page file.
    pub fn left() -> Option<Left> {
        let mut s = Status { length: std::mem::size_of::<Status>() as u32, ..Default::default() };
        // SAFETY: `s` is a MEMORYSTATUSEX that says its own size, as the function asks
        let ok = unsafe { GlobalMemoryStatusEx(&mut s) };
        (ok != 0).then_some(Left { ram: s.avail_phys, all: s.avail_page_file.max(s.avail_phys) })
    }
}

// libc would rather have the calls to the Mach kernel in a crate of their own
#[cfg(target_os = "macos")]
#[allow(deprecated)]
mod macos {
    use super::Left;

    unsafe extern "C" {
        /// The size of the pages the system counts in (mach/vm_page_size.h). A program made for Intel
        /// has pages of 4 kB on Apple silicon too, where the system's have 16.
        static vm_kernel_page_size: libc::vm_size_t;
    }

    /// The resident set of this process.
    pub fn resident() -> Option<u64> {
        // SAFETY: the structure holds numbers only, and any number may be zero
        let mut info: libc::mach_task_basic_info = unsafe { std::mem::zeroed() };
        let mut n = libc::MACH_TASK_BASIC_INFO_COUNT;
        // SAFETY: `info` is what the flavour asks for, and `n` its length in the unit of the call
        let ok = unsafe { libc::task_info(libc::mach_task_self(), libc::MACH_TASK_BASIC_INFO, (&raw mut info).cast(), &mut n) };
        (ok == libc::KERN_SUCCESS).then_some(info.resident_size)
    }

    /// The RAM that is free or only holds files, and what the swap files can grow by on top: macOS
    /// makes them as it needs them, on the disk it starts from.
    pub fn left() -> Option<Left> {
        // each call for the host counts one more user of it, which nothing takes back
        static HOST: std::sync::OnceLock<libc::mach_port_t> = std::sync::OnceLock::new();
        // SAFETY: takes nothing and always gives a port
        let host = *HOST.get_or_init(|| unsafe { libc::mach_host_self() });
        // SAFETY: the structure holds numbers only, and any number may be zero
        let mut pages: libc::vm_statistics64 = unsafe { std::mem::zeroed() };
        let mut n = libc::HOST_VM_INFO64_COUNT;
        // SAFETY: `pages` is what the flavour asks for, and `n` its length in the unit of the call
        let ok = unsafe { libc::host_statistics64(host, libc::HOST_VM_INFO64, (&raw mut pages).cast(), &mut n) };
        if ok != libc::KERN_SUCCESS {
            return None;
        }
        // what was read from files ahead of time counts as free too: once is enough
        let count = pages.free_count.saturating_sub(pages.speculative_count) as u64 + pages.external_page_count as u64 + pages.purgeable_count as u64;
        // SAFETY: the system sets it before the program starts and never changes it
        let ram = count * unsafe { vm_kernel_page_size } as u64;
        // SAFETY: the structure holds numbers and characters only, and any may be zero
        let mut disk: libc::statfs = unsafe { std::mem::zeroed() };
        // SAFETY: the path ends with a zero, and `disk` is the structure the call fills
        let ok = unsafe { libc::statfs(c"/".as_ptr(), &mut disk) };
        (ok == 0).then(|| Left { ram, all: ram.saturating_add(disk.f_bavail.saturating_mul(disk.f_bsize as u64)) })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_what_linux_tells() {
        let text = "MemTotal:       16384000 kB\nMemFree:          100000 kB\nMemAvailable:   12000000 kB\nSwapTotal:       2000000 kB\nSwapFree:        1000000 kB\n";
        assert_eq!(from_meminfo(text), Some(Left { ram: 12_000_000 * 1024, all: 13_000_000 * 1024 }));
        assert_eq!(from_meminfo("MemTotal: 5 kB\n"), None, "a kernel too old to say what is available");
        assert_eq!(field("VmRSS:\t  2048 kB", "VmRSS:"), Some(2048 * 1024));
    }

    #[test]
    fn work_fits_in_ram_with_swap_or_not_at_all() {
        let left = Left { ram: 10, all: 15 };
        assert_eq!([0, 10, 11, 15, 16, u64::MAX].map(|n| left.fit(n)), [Fit::Ram, Fit::Ram, Fit::Swap, Fit::Swap, Fit::No, Fit::No]);
    }

    #[test]
    fn sizes_in_words() {
        assert_eq!([850_000_000, 12_340_000_000, 410_000_000_000, 27_000_000_000_000].map(size), ["850 MB", "12.3 GB", "410 GB", "27 TB"]);
    }

    /// Where the system tells, this process holds something, and what it holds counts as left.
    #[test]
    #[cfg(any(target_os = "linux", target_os = "macos", windows))]
    fn this_computer_has_memory_left() {
        let (left, held) = (Left::now().unwrap(), held().unwrap());
        assert!(held > 1 << 20 && left.ram > held && left.all >= left.ram, "{left:?}, {held} held");
    }
}

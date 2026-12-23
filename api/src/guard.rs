// SPDX-License-Identifier: AGPL-3.0-or-later
//! A fault in FluidCraft itself (a panic: an index outside its list, a case nobody thought of)
//! costs the work it happened in, a run, a command or a drawing, and not the whole program with the
//! other runs and the unsaved work in it.
//!
//! Work that may meet one goes through [`caught`] or [`attempt`], which give the fault back as an
//! error. Anywhere else a fault ends the program, as [`install_hook`] sees to: carrying on after a
//! fault nobody looked at could show wrong results. Every front end installs the hook as it starts.

use std::any::Any;
use std::cell::Cell;
use std::panic::{catch_unwind, AssertUnwindSafe, PanicHookInfo};
use std::sync::{Mutex, MutexGuard, PoisonError};

thread_local! {
    /// How many [`caught`] the thread is inside of.
    static INSIDE: Cell<usize> = const { Cell::new(0) };
}

/// The latest fault's message and where in the source it was, from the hook.
static LATEST: Mutex<Option<(String, String)>> = Mutex::new(None);

/// A fault that was caught.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Fault {
    pub message: String,
    /// The source file and line (empty when no hook is installed).
    pub place: String,
}

impl std::fmt::Display for Fault {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "FluidCraft hit an internal error: {}", self.message)?;
        if !self.place.is_empty() {
            write!(f, " ({})", self.place)?;
        }
        Ok(())
    }
}

fn message(payload: &(dyn Any + Send)) -> String {
    let s = payload.downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| payload.downcast_ref::<String>().cloned());
    s.unwrap_or_else(|| "(no message)".into())
}

/// Do `f`. A fault in it, also on the pool threads it works with, ends `f` and comes back as an error.
/// What `f` was changing is left half done: the caller drops it or puts it back.
pub fn caught<T>(f: impl FnOnce() -> T) -> Result<T, Fault> {
    struct Leave;
    impl Drop for Leave {
        fn drop(&mut self) {
            INSIDE.with(|n| n.set(n.get() - 1));
        }
    }
    INSIDE.with(|n| n.set(n.get() + 1));
    let _leave = Leave;
    catch_unwind(AssertUnwindSafe(f)).map_err(|p| {
        let message = message(&*p);
        let place = lock(&LATEST).as_ref().filter(|(m, _)| *m == message).map(|(_, at)| at.clone()).unwrap_or_default();
        Fault { message, place }
    })
}

/// [`caught`] for work that can also fail in an ordinary way.
pub fn attempt<T>(f: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
    caught(f).unwrap_or_else(|e| Err(e.to_string()))
}

/// Lock `m`, also when a fault ended the thread that held it: what such a lock guards (a run's
/// progress, a cache) is still there to read.
pub fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Whether someone catches a fault of this thread: the thread is inside [`caught`], or it is a
/// worker of a thread pool, which hands the fault to the thread that waits for its work.
fn contained() -> bool {
    INSIDE.with(Cell::get) > 0 || rayon::current_thread_index().is_some() || fluidcraft_fv::team::on_helper()
}

/// Keep where every fault was, for [`caught`], and end the program at one that nobody catches.
/// `tell` hears of each first (to write a crash file, say), with whether the program ends.
pub fn install_hook(tell: impl Fn(&PanicHookInfo<'_>, bool) + Send + Sync + 'static) {
    let previous = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let ends = !contained();
        let place = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        *lock(&LATEST) = Some((message(info.payload()), place));
        previous(info);
        tell(info, ends);
        if ends {
            std::process::abort();
        }
    }));
}

/// Ends the program when the thread that holds it unwinds. The hook does so for a fault of the
/// thread's own; one from a pool's worker reaches the thread without passing the hook again. A front
/// end's main thread holds one, with what to say before the end.
pub struct EndsProgram<F: Fn()>(pub F);

impl<F: Fn()> Drop for EndsProgram<F> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            (self.0)();
            std::process::abort();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rayon::prelude::*;

    #[test]
    fn a_fault_comes_back_as_an_error_from_any_thread_of_the_work() {
        assert_eq!(caught(|| 7), Ok(7));
        assert_eq!(caught(|| panic!("at {}", 3)).map(|_: ()| ()).unwrap_err().message, "at 3");
        let v = [1, 2, 3];
        let i = v.len();
        assert!(caught(|| v[i]).unwrap_err().message.contains("index is 3"));
        let r = caught(|| (0..1000).into_par_iter().for_each(|i| assert!(i != 500, "five hundred")));
        assert_eq!(r.unwrap_err().message, "five hundred");
        // the solver's own team of threads too
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        let r = caught(|| pool.install(|| fluidcraft_fv::team::for_parts(3, |p| assert!(p != 2, "part two"))));
        assert_eq!(r.unwrap_err().message, "part two");

        assert_eq!(attempt(|| Ok(1)), Ok(1));
        assert_eq!(attempt(|| Err::<i32, _>("no such file".to_string())), Err("no such file".into()));
        assert!(attempt(|| -> Result<i32, String> { panic!("odd") }).unwrap_err().starts_with("FluidCraft hit an internal error: odd"));
    }

    #[test]
    fn only_work_inside_caught_and_pool_threads_are_contained() {
        std::thread::spawn(|| {
            assert!(!contained());
            assert_eq!(caught(|| (contained(), caught(contained), contained())), Ok((true, Ok(true), true)));
            let _ = caught(|| panic!("over"));
            assert!(!contained());
        })
        .join()
        .unwrap();
        assert!((0..4).into_par_iter().all(|_| contained()));
    }

    #[test]
    fn a_lock_whose_holder_met_a_fault_is_still_read() {
        let m = Mutex::new(1);
        let _ = caught(|| {
            let mut g = lock(&m);
            *g = 2;
            panic!("while it was held");
        });
        assert!(m.is_poisoned());
        assert_eq!(*lock(&m), 2);
    }

    const CHILD: &str = "FLUIDCRAFT_GUARD_CHILD";

    /// Runs this test again in a process of its own, with the hook: a fault that is caught says where
    /// it was and the program goes on, one that is not ends it.
    #[test]
    fn a_fault_that_is_not_caught_ends_the_program() {
        if let Ok(way) = std::env::var(CHILD) {
            install_hook(|_, ends| println!("told, ends: {ends}"));
            println!("{}", caught(|| panic!("the first")).map(|_: ()| ()).unwrap_err());
            let _whole = EndsProgram(|| println!("last words"));
            match way.as_str() {
                "own" => std::thread::spawn(|| panic!("the second")).join().is_ok(),
                _ => std::thread::spawn(|| {
                    let _whole = EndsProgram(|| println!("last words"));
                    (0..100).into_par_iter().for_each(|i| assert!(i != 50, "the second"));
                })
                .join()
                .is_ok(),
            };
            println!("not reached");
            return;
        }
        for (way, said) in [("own", "told, ends: true"), ("pool", "last words")] {
            let out = std::process::Command::new(std::env::current_exe().unwrap())
                .args(["--exact", "guard::tests::a_fault_that_is_not_caught_ends_the_program", "--nocapture", "--test-threads", "1"])
                .env(CHILD, way)
                .output()
                .unwrap();
            let text = String::from_utf8_lossy(&out.stdout);
            assert!(!out.status.success(), "{way}: {text}");
            assert!(text.contains("told, ends: false\nFluidCraft hit an internal error: the first (") && text.contains("guard.rs:"), "{way}: {text}");
            assert!(text.contains(said) && !text.contains("not reached"), "{way}: {text}");
        }
    }
}

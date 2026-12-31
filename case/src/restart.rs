// SPDX-License-Identifier: AGPL-3.0-or-later
//! Restart files: the solver state saved now and then while a run goes, so a run that dies (a
//! machine that restarts, a power cut, a crash) continues from the last save instead of from
//! the start, and a finished run can be continued for longer.
//!
//! A [`RestartDir`] holds the files of one run, `restart-<step>.fcck` in the
//! [`crate::checkpoint`] format, written atomically: to a temporary file that is flushed to the
//! disk and then renamed over, so a crash while saving leaves the previous file whole. Only the
//! newest [`RestartDir::keep`] files stay. [`RestartDir::latest`] skips files that do not read
//! back whole (checksum), so a damaged newest file falls back to the one before.
//!
//! [`Autosave`] says when the next save is due: every so many minutes of wall-clock time
//! (what matters when a machine can go away) and/or every so many steps.
//!
//! Each file carries `restart/step`, `restart/time` and `restart/saved_ms` next to the
//! solver's own entries, so a reader knows where it continues from without the solver.

use crate::checkpoint::{CheckpointError, Reader, Writer};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

/// How often to save and how many saves to keep.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct AutosaveSettings {
    /// Save every this many minutes of wall-clock time (0: not by time).
    pub every_minutes: f64,
    /// Save every this many time steps or iterations (0: not by steps).
    pub every_steps: u64,
    /// Keep the newest this many files (at least 1).
    pub keep: usize,
}

impl Default for AutosaveSettings {
    /// Every 15 minutes, keeping two: at most a quarter of an hour lost, and a spare file if the
    /// newest is damaged.
    fn default() -> Self {
        AutosaveSettings { every_minutes: 15.0, every_steps: 0, keep: 2 }
    }
}

impl AutosaveSettings {
    /// No automatic saves.
    pub const OFF: AutosaveSettings = AutosaveSettings { every_minutes: 0.0, every_steps: 0, keep: 2 };

    pub fn enabled(&self) -> bool {
        self.every_minutes > 0.0 || self.every_steps > 0
    }

    /// In words, for logs and the GUI.
    pub fn describe(&self) -> String {
        let mut when = vec![];
        if self.every_minutes > 0.0 {
            when.push(format!("every {} min", fmt_num(self.every_minutes)));
        }
        if self.every_steps > 0 {
            when.push(format!("every {} steps", self.every_steps));
        }
        if when.is_empty() {
            return "off".into();
        }
        format!("{}, keeping the last {}", when.join(" and "), self.keep.max(1))
    }
}

fn fmt_num(x: f64) -> String {
    if x == x.round() {
        format!("{x:.0}")
    } else {
        format!("{x}")
    }
}

/// When the next automatic save is due.
pub struct Autosave {
    pub settings: AutosaveSettings,
    last: Instant,
    last_step: u64,
}

impl Autosave {
    /// Count from now and from `step` (the step the run starts or continues at).
    pub fn new(settings: AutosaveSettings, step: u64) -> Autosave {
        Autosave { settings, last: Instant::now(), last_step: step }
    }

    /// Whether a save is due after `step`.
    pub fn due(&self, step: u64) -> bool {
        let s = &self.settings;
        (s.every_steps > 0 && step >= self.last_step + s.every_steps)
            || (s.every_minutes > 0.0 && self.last.elapsed() >= Duration::from_secs_f64(s.every_minutes * 60.0))
    }

    /// How many steps it is from `step` to the one after which a save is due by the count of steps.
    pub fn due_in(&self, step: u64) -> Option<u64> {
        let every = self.settings.every_steps;
        (every > 0).then(|| (self.last_step + every).saturating_sub(step).max(1))
    }

    /// A save was made after `step`.
    pub fn saved(&mut self, step: u64) {
        self.last = Instant::now();
        self.last_step = step;
    }
}

/// One restart file.
#[derive(Clone, Debug, PartialEq)]
pub struct RestartFile {
    pub path: PathBuf,
    pub step: u64,
}

/// What a restart file says about itself.
#[derive(Clone, Debug, PartialEq)]
pub struct RestartInfo {
    pub path: PathBuf,
    pub step: u64,
    /// Physical time (or iteration count of a steady run), as the solver reports it.
    pub time: f64,
    /// When it was written, ms since 1970.
    pub saved_ms: u64,
    pub bytes: u64,
}

/// The restart files of one run.
#[derive(Clone, Debug)]
pub struct RestartDir {
    pub dir: PathBuf,
    /// Newest files kept (at least 1).
    pub keep: usize,
}

const PREFIX: &str = "restart-";
const EXT: &str = ".fcck";

/// The folder of the run that saved the restart file `file`, `<run>/restart/<file>`; none for one that is kept elsewhere.
pub fn run_of(file: &Path) -> Option<&Path> {
    file.parent().filter(|d| d.file_name().is_some_and(|n| n == "restart"))?.parent()
}

/// Start a checkpoint with the restart header: the step and time it continues from.
pub fn writer(step: u64, time: f64) -> Writer {
    let mut w = Writer::new();
    w.scope("restart", |w| {
        w.u64("step", step);
        w.f64("time", time);
        w.u64("saved_ms", crate::results::now_ms());
    });
    w
}

/// Write `bytes` to `path` so that `path` is either the old file or the whole new one, never
/// half of it: write a temporary file next to it, flush it to the disk, rename it over. When the
/// disk is full or the program is closed on the way, the old file is still there. A link is
/// followed (the file it names is replaced, not the link), and a file that is there keeps its
/// permissions; a read-only one is refused, as it is when written into. In a folder that takes no
/// new files the file itself is written into, and what it held is put back when that fails: only
/// there can a program that is closed on the way leave half a file.
pub fn write_atomic(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    write_atomic_with(path, |f| f.write_all(bytes))
}

fn write_atomic_with(path: &Path, write: impl FnOnce(&mut std::fs::File) -> std::io::Result<()>) -> std::io::Result<()> {
    use std::io::{Error, ErrorKind};
    // Only a link is looked up. Another save can put a new file in this one's place while its full path is asked for, and
    // Windows then names the folder where it keeps the old one until everybody has closed it. Nobody may write there.
    let real = if path.is_symlink() { std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf()) } else { path.to_path_buf() };
    let path = real.as_path();
    let old = std::fs::metadata(path).ok().filter(|m| m.is_file()).map(|m| m.permissions());
    if old.as_ref().is_some_and(|p| p.readonly()) {
        return Err(Error::new(ErrorKind::PermissionDenied, "the file is read-only"));
    }
    let tmp = unfinished(path);
    let mut f = match std::fs::File::create(&tmp) {
        // the folder takes no new files, but the file itself may still be written into
        Err(e) if e.kind() == ErrorKind::PermissionDenied && old.is_some() => return write_over(path, write),
        f => f?,
    };
    let whole = write(&mut f).and_then(|()| f.sync_all()).and_then(|()| {
        drop(f);
        old.map_or(Ok(()), |p| std::fs::set_permissions(&tmp, p))?;
        move_into_place(&tmp, path, PATIENCE)
    });
    if whole.is_err() {
        // half a file is of no use, and takes room on a disk that may be full
        let _ = std::fs::remove_file(&tmp);
        return whole;
    }
    // the rename itself reaches the disk with the folder (not possible on Windows, where
    // rename is already durable enough for this)
    #[cfg(unix)]
    if let Some(d) = path.parent() {
        if let Ok(d) = std::fs::File::open(if d.as_os_str().is_empty() { Path::new(".") } else { d }) {
            let _ = d.sync_all();
        }
    }
    Ok(())
}

/// The file beside `path` that it is written in before it is moved into place. Every save has one of
/// its own: with one name for all, two saves of a file at once (two windows, an agent beside Studio)
/// wrote into the same file, and the second found it gone when the first had moved it.
fn unfinished(path: &Path) -> PathBuf {
    use std::sync::atomic::{AtomicU64, Ordering};
    static SAVES: AtomicU64 = AtomicU64::new(0);
    // the time too: another computer that saves in the same folder can have a program of the same number
    let n = SAVES.fetch_add(1, Ordering::Relaxed);
    path.with_file_name(format!(".fluidcraft-{}-{}-{n}.partial", crate::results::now_ms(), std::process::id()))
}

/// Write into the file `path` itself, and put back what it held when that fails. When even this
/// cannot be done (a network folder that went away), the error says that the file is damaged.
fn write_over(path: &Path, write: impl FnOnce(&mut std::fs::File) -> std::io::Result<()>) -> std::io::Result<()> {
    use std::io::Seek;
    let held = std::fs::read(path)?;
    let mut f = std::fs::File::create(path)?;
    let Err(e) = write(&mut f).and_then(|()| f.sync_all()) else { return Ok(()) };
    // on a full disk the half of the new file has to give its room back first
    let back = f.set_len(0).and_then(|()| f.rewind()).and_then(|()| f.write_all(&held)).and_then(|()| f.sync_all());
    Err(match back {
        Ok(()) => e,
        Err(_) => std::io::Error::new(e.kind(), format!("{e}, and the file that was there is damaged")),
    })
}

/// How long a file waits for its place ([`move_into_place`]) where nobody sits and waits for it.
pub const PATIENCE: Duration = Duration::from_secs(2);

/// Rename `tmp` over `path`. Windows refuses that while somebody else has one of the two files: a virus
/// scanner or a sync program (OneDrive) that looks at what was just written, or another save of the same
/// file. There it is tried again and again, for about as long as `patience`.
pub fn move_into_place(tmp: &Path, path: &Path, patience: Duration) -> std::io::Result<()> {
    // (the wait between two tries is 8 ms in the mean)
    let more = if cfg!(windows) && !path.is_dir() { (patience.as_millis() / 8) as u32 } else { 0 };
    patiently(|| std::fs::rename(tmp, path), more)
}

/// Do `rename`, and do it again up to `more` times while Windows says that somebody else has the file.
/// The saves of one program take turns, and the wait between two tries is another one each time: with the
/// same for all, two programs that got in each other's way once would do so the next time too.
fn patiently(mut rename: impl FnMut() -> std::io::Result<()>, more: u32) -> std::io::Result<()> {
    use std::hash::{BuildHasher, Hasher, RandomState};
    use std::sync::{Mutex, TryLockError};
    static TURN: Mutex<()> = Mutex::new(());
    for _ in 0..more {
        let turn = TURN.try_lock();
        if !matches!(turn, Err(TryLockError::WouldBlock)) {
            match rename() {
                // access denied, a sharing violation, a locked part, being deleted, mapped into memory
                Err(e) if matches!(e.raw_os_error(), Some(5 | 32 | 33 | 303 | 1224)) => {}
                done => return done,
            }
        }
        drop(turn);
        // 1 to 15 ms, by chance
        std::thread::sleep(Duration::from_millis(1 + RandomState::new().build_hasher().finish() % 15));
    }
    rename()
}

impl RestartDir {
    pub fn new(dir: impl Into<PathBuf>, keep: usize) -> RestartDir {
        RestartDir { dir: dir.into(), keep: keep.max(1) }
    }

    pub fn path_for(&self, step: u64) -> PathBuf {
        self.dir.join(format!("{PREFIX}{step:010}{EXT}"))
    }

    /// Save the checkpoint `w` (started with [`writer`]) as the file of `step`, then delete all
    /// but the newest [`RestartDir::keep`] files. Returns the file written.
    pub fn save(&self, step: u64, w: Writer) -> std::io::Result<PathBuf> {
        std::fs::create_dir_all(&self.dir)?;
        let path = self.path_for(step);
        write_atomic(&path, &w.finish())?;
        let files = self.list();
        if files.len() > self.keep {
            for f in &files[..files.len() - self.keep] {
                let _ = std::fs::remove_file(&f.path);
            }
        }
        Ok(path)
    }

    /// The restart files, oldest first. Leftover temporary files of an interrupted save are not
    /// listed.
    pub fn list(&self) -> Vec<RestartFile> {
        let mut v: Vec<RestartFile> = std::fs::read_dir(&self.dir)
            .into_iter()
            .flatten()
            .flatten()
            .filter_map(|e| {
                let name = e.file_name().into_string().ok()?;
                let step = name.strip_prefix(PREFIX)?.strip_suffix(EXT)?.parse().ok()?;
                Some(RestartFile { path: e.path(), step })
            })
            .collect();
        v.sort_by_key(|f| f.step);
        v
    }

    /// The newest file that reads back whole, opened; damaged newer files are skipped, with
    /// what was wrong in the returned list.
    pub fn latest(&self) -> Option<(RestartInfo, Reader, Vec<String>)> {
        let mut skipped = vec![];
        for f in self.list().into_iter().rev() {
            match open(&f.path) {
                Ok((info, r)) => return Some((info, r, skipped)),
                Err(e) => skipped.push(format!("{}: {e}", f.path.display())),
            }
        }
        None
    }
}

/// Open a restart file and read its header. Refuses files without a matching checksum.
pub fn open(path: &Path) -> Result<(RestartInfo, Reader), CheckpointError> {
    let data = std::fs::read(path).map_err(|e| CheckpointError::Corrupt(format!("cannot read {}: {e}", path.display())))?;
    let bytes = data.len() as u64;
    let r = Reader::new(data)?;
    if !r.verified {
        return Err(CheckpointError::Corrupt("the file has no checksum (cut short?)".into()));
    }
    let info = RestartInfo {
        path: path.to_path_buf(),
        step: r.u64("restart/step")?,
        time: r.f64("restart/time")?,
        saved_ms: r.u64("restart/saved_ms")?,
        bytes,
    };
    Ok((info, r))
}

/// Seconds since the file was saved.
pub fn age_s(info: &RestartInfo) -> u64 {
    crate::results::now_ms().saturating_sub(info.saved_ms) / 1000
}

/// Where a run continues from, as asked on a command line: `None` (start afresh),
/// the newest file of a restart folder, or one file.
pub fn resolve(asked: &str, default_dir: &Path) -> Result<(RestartInfo, Reader), String> {
    let p = if asked.is_empty() || asked == "latest" { default_dir.to_path_buf() } else { PathBuf::from(asked) };
    if p.is_dir() {
        let dir = RestartDir::new(&p, 1);
        match dir.latest() {
            Some((info, r, skipped)) => {
                for s in skipped {
                    eprintln!("skipped a damaged restart file: {s}");
                }
                Ok((info, r))
            }
            None => Err(format!("no restart file in {}", p.display())),
        }
    } else {
        open(&p).map_err(|e| format!("{}: {e}", p.display()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fluidcraft-restart-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    /// A disk that fills up half-way through a save must not cost the file that was there.
    #[test]
    fn a_write_that_fails_leaves_the_old_file() {
        let d = tmp("atomic");
        std::fs::create_dir_all(&d).unwrap();
        let p = d.join("wing.fluidcraft.toml");
        write_atomic(&p, b"first").unwrap();
        write_atomic(&p, b"second").unwrap();
        let full = write_atomic_with(&p, |f| {
            f.write_all(b"th")?;
            Err(std::io::Error::other("no space left on device"))
        });
        assert_eq!(full.unwrap_err().to_string(), "no space left on device");
        assert_eq!(std::fs::read(&p).unwrap(), b"second");
        assert_eq!(std::fs::read_dir(&d).unwrap().count(), 1, "no temporary file is left behind");
        // a new file is not left half-written either
        let new = d.join("new.toml");
        assert!(write_atomic_with(&new, |_| Err(std::io::Error::other("gone"))).is_err());
        assert!(!new.exists());
        let _ = std::fs::remove_dir_all(&d);
    }

    /// What saver `i` writes: one letter, as many times as the letter says.
    fn text(i: usize) -> Vec<u8> {
        vec![b'a' + i as u8; 20_000 + 5_000 * i]
    }

    /// Save `p` as saver `i`, 25 times and for a quarter of a second at least, and see after each time
    /// that the file holds what one saver wrote, all of it.
    fn save_and_look(p: &Path, i: usize) {
        let since = Instant::now();
        let mut n = 0;
        while n < 25 || since.elapsed() < Duration::from_millis(250) {
            write_atomic(p, &text(i)).unwrap_or_else(|e| panic!("save {n} of saver {i}: {e}"));
            let read = std::fs::read(p).unwrap_or_else(|e| panic!("reading after save {n} of saver {i}: {e}"));
            assert!(read == text((read[0] - b'a') as usize), "half a file after save {n} of saver {i}");
            n += 1;
        }
    }

    /// Two saves of one file can meet: each goes well, the file is whole whenever somebody reads it, and
    /// nothing is left beside it.
    #[test]
    fn saves_of_one_file_at_once_do_not_disturb_each_other() {
        let d = tmp("at-once");
        std::fs::create_dir_all(&d).unwrap();
        let p = d.join("materials.json");
        write_atomic(&p, &text(0)).unwrap();
        std::thread::scope(|s| {
            for i in 0..4 {
                let p = &p;
                s.spawn(move || save_and_look(p, i));
            }
        });
        assert_eq!(std::fs::read_dir(&d).unwrap().count(), 1, "no temporary file is left behind");
        let _ = std::fs::remove_dir_all(&d);
    }

    const PROGRAMS: usize = 3;

    /// The same from programs of their own, as two windows or an agent beside Studio are.
    #[test]
    fn saves_of_one_file_by_several_programs_do_not_disturb_each_other() {
        let d = tmp("programs");
        let saved = d.join("saved");
        std::fs::create_dir_all(&saved).unwrap();
        let start = |i: usize| {
            std::process::Command::new(std::env::current_exe().unwrap())
                .args(["--exact", "restart::tests::one_of_several_programs_that_save", "--ignored", "--nocapture"])
                .env("FLUIDCRAFT_TEST_SAVER", i.to_string())
                .env("FLUIDCRAFT_TEST_FOLDER", &d)
                .stdout(std::process::Stdio::piped())
                .stderr(std::process::Stdio::piped())
                .spawn()
                .unwrap()
        };
        for (i, program) in (0..PROGRAMS).map(start).collect::<Vec<_>>().into_iter().enumerate() {
            let out = program.wait_with_output().unwrap();
            let said = format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
            assert!(out.status.success() && said.contains("1 passed"), "program {i}: {said}");
        }
        assert_eq!(std::fs::read_dir(&saved).unwrap().count(), 1, "no temporary file is left behind");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    #[ignore = "one of the programs that saves_of_one_file_by_several_programs_do_not_disturb_each_other starts"]
    fn one_of_several_programs_that_save() {
        let (Some(d), Ok(i)) = (std::env::var_os("FLUIDCRAFT_TEST_FOLDER").map(PathBuf::from), std::env::var("FLUIDCRAFT_TEST_SAVER")) else { return };
        // they start together: each says that it is there, and waits a while for the others
        std::fs::write(d.join(format!("ready-{i}")), "").unwrap();
        let since = Instant::now();
        while (0..PROGRAMS).any(|k| !d.join(format!("ready-{k}")).exists()) && since.elapsed().as_secs() < 20 {
            std::thread::sleep(Duration::from_millis(1));
        }
        save_and_look(&d.join("saved/materials.json"), i.parse().unwrap());
    }

    /// The part of a save that only Windows needs: it goes on while somebody else has the file, not
    /// for ever, and not after another error.
    #[test]
    fn a_file_that_somebody_else_has_is_tried_again() {
        let tries = std::cell::Cell::new(0);
        let fails = |times: u32, code: i32| {
            tries.set(0);
            let tries = &tries;
            move || {
                tries.set(tries.get() + 1);
                if tries.get() <= times {
                    Err(std::io::Error::from_raw_os_error(code))
                } else {
                    Ok(())
                }
            }
        };
        for code in [5, 32] {
            // the saves of other tests take their turns too: only the tries that were made count
            patiently(fails(12, code), 10_000).unwrap();
            assert_eq!(tries.get(), 13);
            assert_eq!(patiently(fails(99, code), 20).unwrap_err().raw_os_error(), Some(code));
            assert!((2..=21).contains(&tries.get()), "{} tries", tries.get());
        }
        // a full disk (112 on Windows)
        assert_eq!(patiently(fails(99, 112), 20).unwrap_err().raw_os_error(), Some(112));
        assert_eq!(tries.get(), 1);
    }

    #[test]
    fn a_failed_write_into_the_file_itself_puts_back_what_it_held() {
        let d = tmp("over");
        std::fs::create_dir_all(&d).unwrap();
        let p = d.join("wing.fluidcraft.toml");
        std::fs::write(&p, b"first, and longer").unwrap();
        let full = write_over(&p, |f| {
            f.write_all(b"second")?;
            Err(std::io::Error::other("no space left on device"))
        });
        assert_eq!(full.unwrap_err().to_string(), "no space left on device");
        assert_eq!(std::fs::read(&p).unwrap(), b"first, and longer");
        write_over(&p, |f| f.write_all(b"third")).unwrap();
        assert_eq!(std::fs::read(&p).unwrap(), b"third");
        // when it cannot be put back, the error says so
        let gone = write_over(&p, |f| {
            *f = std::fs::File::open(&p)?;
            Err(std::io::Error::other("the network folder went away"))
        });
        assert_eq!(gone.unwrap_err().to_string(), "the network folder went away, and the file that was there is damaged");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The same in a folder that takes no new files, where the file itself is written into. (The
    /// administrator may write everywhere, and takes the usual way here.)
    #[cfg(unix)]
    #[test]
    fn a_folder_that_takes_no_new_files_keeps_the_old_file_too() {
        use std::os::unix::fs::PermissionsExt;
        let d = tmp("closed");
        std::fs::create_dir_all(&d).unwrap();
        let p = d.join("wing.fluidcraft.toml");
        std::fs::write(&p, b"first").unwrap();
        std::fs::set_permissions(&d, std::fs::Permissions::from_mode(0o555)).unwrap();
        let full = write_atomic_with(&p, |f| {
            f.write_all(b"se")?;
            Err(std::io::Error::other("no space left on device"))
        });
        let kept = std::fs::read(&p).unwrap();
        let whole = write_atomic(&p, b"second");
        // open again before the first check, so that a failure leaves no folder that cannot be deleted
        std::fs::set_permissions(&d, std::fs::Permissions::from_mode(0o755)).unwrap();
        assert_eq!(full.unwrap_err().to_string(), "no space left on device");
        assert_eq!(kept, b"first");
        whole.unwrap();
        assert_eq!(std::fs::read(&p).unwrap(), b"second");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[cfg(unix)]
    #[test]
    fn a_link_and_the_permissions_stay_and_a_read_only_file_is_refused() {
        use std::os::unix::fs::PermissionsExt;
        let d = tmp("link");
        std::fs::create_dir_all(d.join("store")).unwrap();
        let (file, link) = (d.join("store/case.toml"), d.join("case.toml"));
        std::fs::write(&file, b"old").unwrap();
        std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o640)).unwrap();
        std::os::unix::fs::symlink(&file, &link).unwrap();
        write_atomic(&link, b"new").unwrap();
        assert!(std::fs::symlink_metadata(&link).unwrap().file_type().is_symlink());
        assert_eq!(std::fs::read(&file).unwrap(), b"new");
        assert_eq!(std::fs::metadata(&file).unwrap().permissions().mode() & 0o777, 0o640);
        std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o440)).unwrap();
        assert_eq!(write_atomic(&link, b"newer").unwrap_err().kind(), std::io::ErrorKind::PermissionDenied);
        assert_eq!(std::fs::read(&file).unwrap(), b"new");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn keeps_the_newest_and_skips_damaged_files() {
        let d = RestartDir::new(tmp("keep"), 2);
        for step in [10, 20, 30] {
            let mut w = writer(step, step as f64 * 0.5);
            w.f64s("u", &[step as f64; 4]);
            d.save(step, w).unwrap();
        }
        let steps: Vec<u64> = d.list().iter().map(|f| f.step).collect();
        assert_eq!(steps, vec![20, 30]);
        let (info, r, skipped) = d.latest().unwrap();
        assert_eq!((info.step, info.time), (30, 15.0));
        assert!(skipped.is_empty());
        assert_eq!(r.f64s("u").unwrap(), vec![30.0; 4]);

        // the newest damaged (a bit flipped, as a bad disk would): fall back to the one before
        let p = d.path_for(30);
        let mut b = std::fs::read(&p).unwrap();
        b[30] ^= 4;
        std::fs::write(&p, b).unwrap();
        let (info, _, skipped) = d.latest().unwrap();
        assert_eq!(info.step, 20);
        assert_eq!(skipped.len(), 1);
        // cut short at an entry boundary: no checksum, refused
        let p = d.path_for(20);
        let b = std::fs::read(&p).unwrap();
        std::fs::write(&p, &b[..b.len() - 28]).unwrap();
        assert!(d.latest().is_none());
        assert!(resolve("latest", &d.dir).is_err());
        // a save interrupted before the rename leaves a temporary file that is not listed
        std::fs::write(unfinished(&d.path_for(40)), b"FCCK").unwrap();
        assert_eq!(d.list().len(), 2);
        let _ = std::fs::remove_dir_all(&d.dir);
    }

    #[test]
    fn autosave_by_steps_and_time() {
        let mut a = Autosave::new(AutosaveSettings { every_minutes: 0.0, every_steps: 5, keep: 1 }, 100);
        assert!(!a.due(104) && a.due(105));
        assert_eq!((a.due_in(100), a.due_in(103), a.due_in(200)), (Some(5), Some(2), Some(1)));
        a.saved(105);
        assert!(!a.due(109));
        let t = Autosave::new(AutosaveSettings { every_minutes: 1e-9, every_steps: 0, keep: 1 }, 0);
        std::thread::sleep(Duration::from_millis(1));
        assert!(t.due(0) && t.due_in(0).is_none());
        assert!(!Autosave::new(AutosaveSettings::OFF, 0).due(1_000_000));
        assert_eq!(AutosaveSettings::default().describe(), "every 15 min, keeping the last 2");
    }
}

//! Child processes started without a console window.
//!
//! On Windows a console program started by a program that has no console of its own (Studio's
//! release build) gets a new console window, which flashes up while it runs. The programs
//! FluidCraft starts on its own (SolidCraft's CLI, the job runner, `tasklist`, `cmd` to open a
//! file, Blender) are started without one. Output that is read (SolidCraft's CLI, `tasklist`,
//! Blender's renders) still comes through pipes.
//!
//! Such a child does not share the console of its parent, also when the parent has one (a debug
//! build, or a command run in a terminal): Ctrl+C and closing the terminal do not reach it. That
//! suits the job runner, whose runs go on after Studio closes; a program that must end with the
//! terminal is started with `Command::new`.

use std::ffi::OsStr;
use std::process::Command;

/// `CREATE_NO_WINDOW`: the child gets no console window.
#[cfg(windows)]
const CREATE_NO_WINDOW: u32 = 0x0800_0000;

/// A [`Command`] for `program` that opens no console window on Windows (elsewhere it is
/// `Command::new`).
pub fn command(program: impl AsRef<OsStr>) -> Command {
    let mut cmd = Command::new(program);
    no_console(&mut cmd);
    cmd
}

/// Start `cmd` without a console window on Windows; elsewhere it is left as it is.
pub fn no_console(cmd: &mut Command) -> &mut Command {
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        cmd.creation_flags(CREATE_NO_WINDOW);
    }
    cmd
}

#[cfg(test)]
mod tests {
    #[cfg(windows)]
    #[test]
    fn output_is_read_without_a_console() {
        let o = super::command("cmd").args(["/C", "echo", "fluidcraft"]).output().unwrap();
        assert!(o.status.success());
        assert_eq!(String::from_utf8_lossy(&o.stdout).trim(), "fluidcraft");
    }

    #[cfg(unix)]
    #[test]
    fn output_is_read() {
        let o = super::command("sh").args(["-c", "echo fluidcraft"]).output().unwrap();
        assert!(o.status.success());
        assert_eq!(String::from_utf8_lossy(&o.stdout).trim(), "fluidcraft");
    }
}

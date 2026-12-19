// SPDX-License-Identifier: AGPL-3.0-or-later
//! Embed the Explorer icon for MSVC releases and MinGW builds.

use std::{env, io::ErrorKind, path::PathBuf, process::Command};

fn main() {
    if env::var("CARGO_CFG_TARGET_OS").as_deref() != Ok("windows") {
        return;
    }
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=icon.rc");
    println!("cargo:rerun-if-changed=../site/assets/app.ico");

    let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let target = env::var("TARGET").unwrap();
    let msvc = target.ends_with("-msvc");
    let (mut compiler, resource) = if msvc {
        let resource = out.join("icon.res");
        let mut rc = find_msvc_tools::find(&target, "rc.exe").unwrap_or_else(|| Command::new("rc.exe"));
        rc.args(["/nologo", "/fo"]).arg(&resource).arg("icon.rc");
        (rc, resource)
    } else {
        let resource = out.join("icon.o");
        let arch = env::var("CARGO_CFG_TARGET_ARCH").unwrap();
        let program = if cfg!(windows) { "windres".to_owned() } else { format!("{arch}-w64-mingw32-windres") };
        let mut windres = Command::new(program);
        windres.args(["-O", "coff", "icon.rc"]).arg(&resource);
        (windres, resource)
    };

    match compiler.status() {
        Ok(status) if status.success() => println!("cargo:rustc-link-arg-bin=fluidcraft-studio={}", resource.display()),
        Ok(status) => panic!("Studio icon compilation failed: {status}"),
        Err(error) if !msvc && error.kind() == ErrorKind::NotFound => {
            println!("cargo:warning=windres unavailable; building Studio without an Explorer icon");
        }
        Err(error) => panic!("Cannot start Studio icon resource compiler: {error}"),
    }
}

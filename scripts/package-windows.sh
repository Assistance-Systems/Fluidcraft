#!/usr/bin/env bash
# SPDX-License-Identifier: AGPL-3.0-or-later
# Builds the Windows package fluidcraft-<version>-windows-x64.zip with the layout in
# packaging/README.md. Local builds and the Release workflow use this script, so the package
# looks the same every time. Do not assemble zips by hand.
#
#   scripts/package-windows.sh                      cross-build (mingw) and package into dist/
#   scripts/package-windows.sh --out /mnt/project-files/fluidcraft
#   scripts/package-windows.sh --no-build --bin-dir target/x86_64-pc-windows-msvc/release
#
# Options:
#   --out DIR       where the zip goes (default dist/)
#   --version V     package version (default: the workspace version in Cargo.toml)
#   --no-build      use existing executables from --bin-dir. The fv test programs of the reference cases are taken
#                   from cargo's list in --bin-dir/reference-tests.txt (the "executable" paths of cargo test --no-run
#                   --message-format=json), else the newest <test>-<hash>.exe under deps/ or build/*/*/out/ is used
#   --bin-dir DIR   where fluidcraft.exe etc. are (default target/x86_64-pc-windows-gnu/release)
#   --keep          keep the unzipped folder, target/package/fluidcraft-<version>-windows-x64
set -euo pipefail
cd "$(dirname "$0")/.."

# set -e must never end this script with a bare exit code: whatever stops it says what failed
die() { echo "$*" >&2; exit 1; }

OUT=dist
VERSION=""
BUILD=1
BIN=target/x86_64-pc-windows-gnu/release
KEEP=0
while [ $# -gt 0 ]; do
  case "$1" in
    --out) OUT="$2"; shift 2 ;;
    --version) VERSION="$2"; shift 2 ;;
    --no-build) BUILD=0; shift ;;
    --bin-dir) BIN="$2"; shift 2 ;;
    --keep) KEEP=1; shift ;;
    -h|--help) sed -n '2,/^[^#]/{/^#/p;}' "$0"; exit 0 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
# the last step packs the folder with zip or 7z: say now that neither is there, not after the long steps
command -v zip > /dev/null || command -v 7z > /dev/null || die "neither zip nor 7z found: install one of them to pack the package"
# reference cases (packaging/windows/examples/reference-cases): fv examples and fv test programs
REF_EXAMPLES="kcs taltech_wedge"
REF_TESTS="vof_flow vof_wedge turbulence backstep simple dfg scalar gamma_re_theta transition"
[ -n "$VERSION" ] || VERSION=$(sed -n '/^\[workspace.package\]/,/^\[/s/^version = "\(.*\)"/\1/p' Cargo.toml)
[ -n "$VERSION" ] || die "no version: pass --version, or set version in [workspace.package] of Cargo.toml"
COMMIT=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)
DATE=$(date +%Y-%m-%d)

if [ "$BUILD" = 1 ]; then
  export CARGO_TARGET_X86_64_PC_WINDOWS_GNU_LINKER=${CARGO_TARGET_X86_64_PC_WINDOWS_GNU_LINKER:-x86_64-w64-mingw32-gcc}
  cargo build --release --target x86_64-pc-windows-gnu --features fluidcraft/gpu \
    -p fluidcraft -p fluidcraft-studio -p fluidcraft-mcp --bins --example bench_gpu
  # the programs of the reference cases (examples/reference-cases/programs)
  cargo build --release --target x86_64-pc-windows-gnu -p fluidcraft-fv $(printf -- '--example %s ' $REF_EXAMPLES)
  # cargo's list of the test programs goes to reference-tests.txt (JSON on stdout); the build output stays visible (stderr)
  cargo test --release --no-run --target x86_64-pc-windows-gnu -p fluidcraft-fv $(printf -- '--test %s ' $REF_TESTS) \
    --message-format=json-render-diagnostics | sed -n 's/.*"executable":"\([^"]*\)".*/\1/p' > "$BIN/reference-tests.txt" ||
    die "cargo test --no-run of the reference tests failed (see above)"
fi
BENCH="$BIN/examples/bench_gpu.exe"
[ -f "$BENCH" ] || BENCH="$BIN/bench_gpu.exe"
for f in "$BIN/fluidcraft.exe" "$BIN/fluidcraft-studio.exe" "$BIN/fluidcraft-mcp.exe" "$BENCH"; do
  [ -f "$f" ] || { echo "missing $f (build first or pass --bin-dir)" >&2; exit 1; }
done

# Sets FOUND to the test program of one test name, or to "" when there is none. A test program is called <name>-<hex>, with .exe
# on Windows, and cargo puts it in different places: under deps/ before cargo 1.100, under build/<package>/<hash>/out/ since. So
# the file name decides, in any folder:
# 1. cargo's own list, reference-tests.txt: the "executable" paths of cargo test --no-run --message-format=json, one per line,
#    written when this script built the programs or by the Release workflow. A Windows path is JSON-escaped there
#    ("D:\\a\\x\\out\\vof_flow-1a2b.exe", every backslash doubled; cargo joins the package folder with a /). The
#    function turns it into D:/a/x/out/vof_flow-1a2b.exe, which bash's cp accepts. The last one that exists wins.
# 2. else the newest one under deps/ or build/*/*/out/. The search cannot tell a test program from an example of the same name
#    (dfg is both); the list can.
find_test_program() {
  local t="$1" c b bs=$'\\'
  FOUND=""
  if [ -f "$BIN/reference-tests.txt" ]; then
    while IFS= read -r c || [ -n "$c" ]; do
      c=${c%$'\r'}
      c=${c//"$bs$bs"//}
      c=${c//"$bs"//}
      b=${c##*/}
      if [[ $b =~ ^$t-[0-9a-f]+(\.exe)?$ ]] && [ -f "$c" ]; then FOUND=$c; fi
    done < "$BIN/reference-tests.txt"
  fi
  if [ -z "$FOUND" ]; then
    for c in "$BIN"/deps/"$t"-*.exe "$BIN"/build/*/*/out/"$t"-*.exe; do
      b=${c##*/}
      if [[ $b =~ ^$t-[0-9a-f]+\.exe$ ]] && [ -f "$c" ]; then
        if [ -z "$FOUND" ] || [ "$c" -nt "$FOUND" ]; then FOUND=$c; fi
      fi
    done
  fi
}
# the programs of the reference cases are looked up first, so that a missing one stops the script before its long steps
# (licences, Santa case, documentation)
REF_PROGRAMS=()   # name=path of each program
for e in $REF_EXAMPLES; do
  f="$BIN/examples/$e.exe"; [ -f "$f" ] || f="$BIN/$e.exe"
  [ -f "$f" ] || { echo "missing $f (build first or pass --bin-dir)" >&2; exit 1; }
  REF_PROGRAMS+=("$e=$f")
done
for t in $REF_TESTS; do
  find_test_program "$t"
  [ -n "$FOUND" ] || die "missing test program $t: not in $BIN/reference-tests.txt, and no $t-<hash>.exe under $BIN/deps or $BIN/build/*/*/out (build it first: cargo test --release --no-run -p fluidcraft-fv --test $t, with the package's --target)"
  REF_PROGRAMS+=("$t=$FOUND")
done

NAME="fluidcraft-$VERSION-windows-x64"
STAGE="target/package/$NAME"
rm -rf "$STAGE"
mkdir -p "$STAGE" "$OUT"

# top level: the three programs, licence, start and news files
cp "$BIN/fluidcraft.exe" "$BIN/fluidcraft-studio.exe" "$BIN/fluidcraft-mcp.exe" LICENSE "$STAGE/"
sed -e "s/@VERSION@/$VERSION/" -e "s/@COMMIT@/$COMMIT/" -e "s/@DATE@/$DATE/" packaging/windows/README.txt > "$STAGE/README.txt"
cp packaging/windows/WHATS_NEW.txt "$STAGE/WHATS_NEW.txt"
# licences of every open-source crate compiled into the programs
TRIPLE=$(basename "$(dirname "$BIN")")
case "$TRIPLE" in *-windows-*) ;; *) TRIPLE=x86_64-pc-windows-gnu ;; esac
cargo run -q -p xtask -- licenses --target "$TRIPLE" --out "$STAGE/THIRD_PARTY_LICENSES.txt"
# examples and the hand-written tools
cp -r packaging/windows/examples "$STAGE/"
# the Santa case (Mach 3.5), generated through the command layer: open it in Studio and press Run. The generator runs on this machine.
# When this machine is the target (the Windows runner), build it for the target, so that it reuses the package build: without
# --target cargo builds the whole program tree a second time for the host, into target/release. When cross-building, the host
# build is the one that runs.
HOST=$(rustc -vV 2>/dev/null | sed -n 's/^host: //p' || true)
HOST=${HOST%$'\r'}
SANTA_TARGET=""
SANTA_NOTE="for the host ${HOST:-(unknown)}, which runs it"
if [ "$HOST" = "$TRIPLE" ]; then SANTA_TARGET=$TRIPLE; SANTA_NOTE="for $TRIPLE, reusing the package build"; fi
echo "santa_case: building $SANTA_NOTE"
cargo run -q --release ${SANTA_TARGET:+--target "$SANTA_TARGET"} -p fluidcraft-api --example santa_case -- --out "$STAGE/examples/santa" >/dev/null
printf 'Santa, his sleigh and Rudolph at Mach 3.5 (density-based solver).\r\nOpen santa.fluidcraft.toml in fluidcraft-studio.exe and press Run.\r\n' > "$STAGE/examples/santa/README.txt"
# the examples on Studio's start page: a folder with example.txt (title, one-line description) and preview.png
printf 'Supersonic: Santa and Rudolph at Mach 3.5\nShock waves around Santa, his sleigh and Rudolph, and why Rudolph'"'"'s nose glows red. About 360 000 cells on the CPU: the run takes a while.\n' > "$STAGE/examples/santa/example.txt"
cp packaging/windows/example-previews/santa.png "$STAGE/examples/santa/preview.png"
# the others: generated through the command layer too (they need no outside file)
cargo run -q --release ${SANTA_TARGET:+--target "$SANTA_TARGET"} -p fluidcraft-api --example start_examples -- --out "$STAGE/examples" >/dev/null
for e in sphere-wake wing-vortices pipe-bend house-and-trees chip-cooling; do cp "packaging/windows/example-previews/$e.png" "$STAGE/examples/$e/preview.png"; done
# the reference cases: their programs, and the data files the programs read from the working folder
REF="$STAGE/examples/reference-cases"
mkdir -p "$REF/programs"
# Openable projects have one source in the repository. Copy only their inputs, never saved
# runs or generated mesh caches that a developer may have left beside a case.
cp examples/reference-cases/README.md "$REF/PROJECTS.md" || die "cannot copy examples/reference-cases/README.md to $REF/PROJECTS.md"
while IFS= read -r INPUT || [ -n "$INPUT" ]; do
  INPUT=${INPUT%$'\r'}
  [ -n "$INPUT" ] || continue
  DEST="$REF/$INPUT"
  mkdir -p "$(dirname "$DEST")"
  cp "examples/reference-cases/$INPUT" "$DEST" || die "missing reference-project input: $INPUT"
done < examples/reference-cases/package-files.txt
for p in "${REF_PROGRAMS[@]}"; do cp "${p#*=}" "$REF/programs/${p%%=*}.exe"; done
cp validation/vof-taltech-wedge/run_*.csv "$REF/taltech-wedge-3d/" || die "no measured data in validation/vof-taltech-wedge/run_*.csv, or $REF/taltech-wedge-3d/ is missing"
cp fv/tests/data/dfg_h010.msh "$REF/cylinder-in-a-channel/" || die "cannot copy fv/tests/data/dfg_h010.msh to $REF/cylinder-in-a-channel/"
mkdir -p "$STAGE/tests"
cp packaging/windows/tests/* "$STAGE/tests/" || die "cannot copy packaging/windows/tests/* to $STAGE/tests/"
cp "$BENCH" "$STAGE/tests/bench_gpu.exe"
# generated from docs/user-guide.md, VALIDATION.md and validation/: documentation/, validation/, tests/Quick test*
cargo run -q -p xtask -- docs --out "$STAGE" --version "$VERSION"

# the layout rule: nothing else at the top level
ALLOWED="fluidcraft.exe fluidcraft-studio.exe fluidcraft-mcp.exe LICENSE THIRD_PARTY_LICENSES.txt README.txt WHATS_NEW.txt examples validation tests documentation"
for f in "$STAGE"/*; do
  b=$(basename "$f")
  case " $ALLOWED " in *" $b "*) ;; *) echo "unexpected top-level entry '$b' (see packaging/README.md)" >&2; exit 1 ;; esac
done
grep -q "FluidCraft" "$STAGE/WHATS_NEW.txt" || die "WHATS_NEW.txt does not mention FluidCraft: check packaging/windows/WHATS_NEW.txt"
head -1 "$STAGE/WHATS_NEW.txt" | grep -q "$VERSION" || echo "warning: WHATS_NEW.txt does not name version $VERSION; update packaging/windows/WHATS_NEW.txt" >&2

ZIP="$(cd "$OUT" && pwd)/$NAME.zip"
rm -f "$ZIP"
if command -v zip > /dev/null; then
  (cd target/package && zip -qr -X "$ZIP" "$NAME") || die "zip failed: $ZIP"
elif command -v 7z > /dev/null; then
  # 7z reports its errors on stdout: show them when it fails
  LOG7=$(cd target/package && 7z a "$ZIP" "$NAME" 2>&1) || { echo "$LOG7" >&2; die "7z failed: $ZIP"; }
else
  die "neither zip nor 7z found: install one of them to pack $NAME"
fi
[ -f "$ZIP" ] || die "the zip was not written: $ZIP"
[ "$KEEP" = 1 ] || rm -rf "$STAGE"
echo "wrote $ZIP ($(du -h "$ZIP" | cut -f1))"

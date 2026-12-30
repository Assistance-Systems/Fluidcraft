#!/usr/bin/env bash
# SPDX-License-Identifier: AGPL-3.0-or-later
# Puts the examples and the documentation into a Linux or macOS package folder, so that Studio's
# start page shows "Try an example" there too, as it does in the Windows zip. The Release workflow
# calls it for the Linux tar.gz, the AppImage and the macOS tar.gz.
#
#   scripts/package-unix-extras.sh --dest DIR --target TRIPLE --readme FILE --version V
#
# Writes into DIR:
#   examples/<name>/   the start-page examples (example.txt, preview.png, case, geometry) and the
#                      sphere and ellipsoid case files (no .bat files: those are for Windows)
#   documentation/     the guides, validation pages and WHATS_NEW.txt (open index.html)
#   VALIDATION.md      validation report with links to the bundled documentation
#   README.txt         FILE with @VERSION@ replaced (packaging/linux/README.txt or packaging/macos/README.txt)
#
# The generators run on this machine (the build machine), through the command layer.
set -euo pipefail
cd "$(dirname "$0")/.."
die() { echo "$*" >&2; exit 1; }

DEST=""; TARGET=""; README=""; VERSION=""
while [ $# -gt 0 ]; do
  case "$1" in
    --dest) DEST="$2"; shift 2 ;;
    --target) TARGET="$2"; shift 2 ;;
    --readme) README="$2"; shift 2 ;;
    --version) VERSION="$2"; shift 2 ;;
    -h|--help) sed -n '2,/^[^#]/{/^#/p;}' "$0"; exit 0 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
[ -n "$DEST" ] && [ -n "$README" ] && [ -n "$VERSION" ] || die "usage: $0 --dest DIR --target TRIPLE --readme FILE --version V"
[ -f "$README" ] || die "no such file: $README"
mkdir -p "$DEST/examples"

# build the generators for the target when this machine is the target (reuses the package build),
# else for the host, which runs them
HOST=$(rustc -vV 2>/dev/null | sed -n 's/^host: //p' || true)
GEN_TARGET=""
if [ -n "$TARGET" ] && [ "$HOST" = "$TARGET" ]; then GEN_TARGET=$TARGET; fi
GEN=(cargo run -q --release ${GEN_TARGET:+--target "$GEN_TARGET"} -p fluidcraft-api)

# Santa (Mach 3.5), then the ball, the wing, the pipe bend, the house behind trees and the chip
"${GEN[@]}" --example santa_case -- --out "$DEST/examples/santa" > /dev/null
printf 'Santa, his sleigh and Rudolph at Mach 3.5 (density-based solver).\nOpen santa.fluidcraft.toml in Studio and press Run.\n' > "$DEST/examples/santa/README.txt"
printf 'Supersonic: Santa and Rudolph at Mach 3.5\nShock waves around Santa, his sleigh and Rudolph, and why Rudolph'"'"'s nose glows red. About 360 000 cells on the CPU: the run takes a while.\n' > "$DEST/examples/santa/example.txt"
cp packaging/windows/example-previews/santa.png "$DEST/examples/santa/preview.png"
"${GEN[@]}" --example start_examples -- --out "$DEST/examples" > /dev/null
for e in sphere-wake wing-vortices pipe-bend house-and-trees chip-cooling; do cp "packaging/windows/example-previews/$e.png" "$DEST/examples/$e/preview.png"; done
# the two older cases (case file and geometry only)
for e in sphere ellipsoid; do
  mkdir -p "$DEST/examples/$e"
  cp packaging/windows/examples/$e/*.fluidcraft.toml packaging/windows/examples/$e/*.stl "$DEST/examples/$e/"
done

# documentation: xtask writes the Windows extras too; keep documentation/ only
TMP=$(mktemp -d)
cargo run -q -p xtask -- docs --out "$TMP" --version "$VERSION" > /dev/null
[ -f "$TMP/documentation/index.html" ] || die "xtask docs wrote no documentation/index.html"
cp -r "$TMP/documentation" "$DEST/documentation"
cp packaging/windows/WHATS_NEW.txt "$DEST/documentation/WHATS_NEW.txt"
rm -rf "$TMP"

# The source report links to the repository. The package has its own offline start page and logo.
sed '1s|href="README.md"|href="documentation/index.html"|; 1s|src="site/assets/|src="documentation/assets/|' VALIDATION.md > "$DEST/VALIDATION.md"
sed "s/@VERSION@/$VERSION/g" "$README" > "$DEST/README.txt"
echo "examples and documentation written to $DEST"

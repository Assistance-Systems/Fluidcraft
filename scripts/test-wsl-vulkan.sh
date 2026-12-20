#!/usr/bin/env bash
# SPDX-License-Identifier: AGPL-3.0-or-later
# Experimental, headless WSL2 Vulkan test. Nothing is installed system-wide.
# Usage: bash scripts/test-wsl-vulkan.sh 'part of the GPU name' [--build] [--sphere | --dispatch | --pressure]
# Ubuntu prerequisites for --build: build-essential ca-certificates curl git xz-utils
# python3-venv ninja-build pkg-config bison flex libdrm-dev libexpat1-dev
# libzstd-dev zlib1g-dev libelf-dev glslang-tools and vulkan-tools.
# --build downloads Mesa, its Meson subprojects and Python build tools if needed.
# --sphere adds the CPU/GPU sphere after the short hardware test succeeds.
# Without --build, use the cached driver or pass DZN_ICD=/absolute/path/to/dzn_icd.json.
if [[ ${BASH_SOURCE[0]} != "$0" ]]; then
    echo 'Run this script with bash, not source.' >&2
    return 2
fi
set -euo pipefail
die() { printf '%s\n' "$*" >&2; exit 1; }
usage() {
    echo "usage: bash scripts/test-wsl-vulkan.sh 'GPU name' [--build] [--sphere | --dispatch | --pressure]"
    echo "       bash scripts/test-wsl-vulkan.sh --self-test"
    echo "Use --build once to fetch and compile an experimental Mesa Dozen in your own cache."
    echo "Use --sphere to add both sphere runs after the channel test. Never run as root."
    echo "Use --dispatch to compare two GPU scheduling options on one sphere mesh."
    echo "Use --pressure to time AMG reuse and FP64/mixed pressure cycles on the same mesh."
}
# Keep the device type, name and float support together even on multi-GPU hosts.
physical_f64() {
    awk -v name="$1" '
        /^[[:space:]]*GPU[0-9]+:/ || /VkPhysicalDeviceProperties:$/ { matched=physical=0 }
        /^[[:space:]]*deviceName[[:space:]]*=/ { matched=index(tolower($0),tolower(name)) > 0 }
        /^[[:space:]]*deviceType[[:space:]]*=/ { physical=$0 ~ /(DISCRETE|INTEGRATED)_GPU/ }
        /^[[:space:]]*shaderFloat64[[:space:]]*=/ && matched && physical && $NF=="true" { found=1 }
        END { exit !found }
    '
}
# Compare the identity wgpu actually opened, including its backend and type.
channel_device() {
    awk -v name="$1" '
        /GPU: / {
            sub(/^.*GPU: /, "")
            if (!sub(/ \(f64 true\)$/, "") || !index(tolower($0),tolower(name)) ||
                $0 !~ /\(Vulkan, (Discrete|Integrated)Gpu\)$/) exit 1
            selected=$0
            n++
        }
        END { if (n!=1) exit 1; print selected }
    '
}
sphere_pair() {
    awk -v device="$1" '
        /device: / { sub(/^.*device: /, ""); n++; if ($0!=device) bad=1 }
        /cqr=false gpu=true .* step=100 / { baseline++ }
        /cqr=true gpu=true .* step=100 / { treated++ }
        END { exit (bad || n!=2 || baseline!=1 || treated!=1) }
    '
}
self_test() {
    local device="Example (Vulkan, DiscreteGpu)" info
    info=$'GPU0:\n deviceType = PHYSICAL_DEVICE_TYPE_DISCRETE_GPU\n deviceName = Example\n shaderFloat64 = true'
    physical_f64 example <<< "$info" || die "Did not recognize FP64."
    info=${info%true}$'false\nGPU1:\n deviceType = PHYSICAL_DEVICE_TYPE_CPU\n deviceName = llvmpipe\n shaderFloat64 = true'
    if physical_f64 Example <<< "$info"; then die "Combined two different adapters."; fi
    if channel_device llvmpipe <<< "GPU: llvmpipe (Vulkan, Cpu) (f64 true)"; then die "Accepted software."; fi
    [[ $(channel_device example <<< "test ... GPU: $device (f64 true)") == "$device" ]] || die "Device parsing failed."
    info="device: $device
cqr=false gpu=true cells=1 step=100 cd=1
device: $device
cqr=true gpu=true cells=1 step=100 cd=1"
    sphere_pair "$device" <<< "$info" || die "Pair parsing failed."
    if sphere_pair "$device" <<< "${info/Example/Other}"; then die "Accepted a changed device."; fi
    if sphere_pair "$device" <<< "${info/cqr=true/cqr=false}"; then die "Accepted two baseline runs."; fi
    echo "Log checks passed. No hardware was used."
}
if [[ ${1:-} == --self-test ]]; then self_test; exit 0; fi
if (( $# == 0 )); then usage >&2; exit 2; fi
if [[ $1 == --help ]]; then usage; exit 0; fi
adapter=$1
shift
[[ -n "$adapter" && "$adapter" != -* ]] || die "Specify a physical GPU name."
build=0
sphere=0
dispatch=0
pressure=0
for arg in "$@"; do
    case "$arg" in
        --build) build=1 ;;
        --sphere) sphere=1 ;;
        --dispatch) dispatch=1 ;;
        --pressure) pressure=1 ;;
        *) usage >&2; exit 2 ;;
    esac
done
(( sphere + dispatch + pressure <= 1 )) || die "Use one of --sphere, --dispatch or --pressure."
(( EUID != 0 )) || die "Run as an ordinary WSL user."
[[ -c /dev/dxg && -r /usr/lib/wsl/lib/libdxcore.so && -r /usr/lib/wsl/lib/libd3d12.so ]] ||
    die "WSL GPU access or the Direct3D 12 libraries are missing."
command -v vulkaninfo >/dev/null || die "Install vulkan-tools in WSL."
command -v cargo >/dev/null || die "Cargo is missing in WSL."
cd "$(dirname "$0")/.."
version=26.2.5
root="$HOME/.cache/fluidcraft/dzn-$version"
prefix="$root/install"
umask 077
mkdir -p "$root"
exec 9>"$root/lock"
flock -n 9 || die "Another WSL Vulkan test is using this directory."
log=$(mktemp -d "$root/log.XXXXXXXX")
echo "WSL Vulkan logs: $log"
# Mesa release checksum from https://docs.mesa3d.org/relnotes/26.2.5.html
build_driver() (
    set -euo pipefail
    export PATH=/usr/bin:/bin
    unset PYTHONHOME PYTHONPATH VIRTUAL_ENV CONDA_PREFIX LD_LIBRARY_PATH PKG_CONFIG_PATH
    cd "$root"
    if command -v dpkg-query >/dev/null; then
        missing=()
        for pkg in build-essential ca-certificates curl git xz-utils python3-venv ninja-build pkg-config \
            bison flex libdrm-dev libexpat1-dev libzstd-dev zlib1g-dev libelf-dev glslang-tools; do
            if ! dpkg-query -W -f='${Status}' "$pkg" 2>/dev/null | grep -q 'ok installed$'; then
                missing+=("$pkg")
            fi
        done
        if (( ${#missing[@]} )); then
            echo "Missing Ubuntu build packages. Review and install with:"
            echo "sudo apt install --no-install-recommends ${missing[*]}"
            exit 2
        fi
    fi
    for tool in gcc g++ git python3 pkg-config ninja curl sha256sum xz flex bison; do
        command -v "$tool" >/dev/null || die "Missing build tool: $tool"
    done
    echo "Building experimental Dozen in $root with two build jobs."
    python3 -m venv tools
    export PATH="$root/tools/bin:$PATH"
    python3 -m pip --isolated --require-virtualenv --disable-pip-version-check install 'meson>=1.5,<2' mako pyyaml packaging ply
    archive="mesa-$version.tar.xz"
    checksum=794b3d1729075dae7ebd47c7283b7ca0cdb5dec668f7f11cc0a5d82f6138a0a5
    if ! echo "$checksum  $archive" | sha256sum --check --status 2>/dev/null; then
        curl --fail --location --retry 2 --proto '=https' -o "$archive" "https://archive.mesa3d.org/$archive"
    fi
    echo "$checksum  $archive" | sha256sum --check || die "Mesa checksum mismatch."
    if [[ ! -f "mesa-$version/.unpacked" ]]; then
        tar -xf "$archive"
        touch "mesa-$version/.unpacked"
    fi
    meson setup build "mesa-$version" --prefix="$prefix" --libdir=lib --buildtype=release \
        -Dvulkan-drivers=microsoft-experimental -Dgallium-drivers= -Dplatforms= \
        -Dllvm=disabled -Dglx=disabled -Degl=disabled -Dopengl=false
    ninja -C build -j2 install
)
# Do not compete with other visible reference runs, even during the Mesa build.
busy='^(foamrun|.*foam|mpirun|cargo|rustc|ninja|fluidcraft|flowcraft|sphere_fv|gpu_.*)(\.exe)?$'
if ps -eo comm= | grep -Ei "$busy"; then
    die "A simulation or build may still be running. Try again later."
fi
if command -v tasklist.exe >/dev/null; then
    if win=$(tasklist.exe /NH /FO CSV 2>/dev/null); then
        if awk -F'"' '{print $2}' <<< "$win" | grep -Ei "$busy"; then
            die "A Windows simulation or build may still be running. Try again later."
        fi
    else
        echo "Windows tasks unavailable. Confirm the machine is idle before using timings." >&2
    fi
fi
icd=${DZN_ICD:-}
if [[ -z "$icd" ]]; then
    if [[ ! -f "$prefix/lib/libvulkan_dzn.so" ]] || ! compgen -G "$prefix/share/vulkan/icd.d/dzn_icd*.json" >/dev/null; then
        (( build )) || die "No cached Dozen driver. Use --build once, or set DZN_ICD."
        build_driver > >(tee "$log/build.log") 2>&1
    fi
    manifests=("$prefix"/share/vulkan/icd.d/dzn_icd*.json)
    icd=${manifests[0]}
fi
[[ "$icd" = /* && -f "$icd" && -r "$icd" && "$icd" != *:* ]] || die "Need one readable absolute DZN_ICD path: $icd"
echo "Experimental Vulkan driver: $icd"
export LD_LIBRARY_PATH="/usr/lib/wsl/lib:$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export VK_DRIVER_FILES="$icd"
unset VK_ICD_FILENAMES VK_LOADER_DRIVERS_SELECT VK_LOADER_DRIVERS_DISABLE
ulimit -c 0
if ! timeout -k 5s 45s env -u DISPLAY -u WAYLAND_DISPLAY vulkaninfo >"$log/vulkan.txt" 2>"$log/vulkan.err"; then
    tail -n 15 "$log/vulkan.err" >&2
    die "Vulkan device creation failed. Stop here and inspect the driver log."
fi
grep -E '^[[:space:]]*(deviceName|deviceType|shaderFloat64|driverName|conformanceVersion)[[:space:]]*=' "$log/vulkan.txt" || :
physical_f64 "$adapter" < "$log/vulkan.txt" || die "No matching hardware Vulkan device with shaderFloat64."
# Dozen may report conformance 0. Scope this experimental opt-in to the test process.
export WGPU_BACKEND=vulkan WGPU_ADAPTER_NAME="$adapter"
export WGPU_ALLOW_UNDERLYING_NONCOMPLIANT_ADAPTER=1
bash scripts/test-cell-quality.sh --gpu 2>&1 | tee "$log/channel.log"
device=$(channel_device "$adapter" < "$log/channel.log") || die "No matching wgpu hardware with FP64."
echo "Verified channel on $device (FP32 and FP64)."
if (( pressure )); then
    bash scripts/test-cell-quality.sh --pressure 2>&1 | tee "$log/pressure.log"
    sphere_pair "$device" < "$log/pressure.log" || die "Unconfirmed sphere pair. Discard the timings."
    grep -q '^test result: ok. 2 passed; 0 failed;' "$log/pressure.log" || die "Missing pressure regressions."
    grep -q '^pressure_checks passed runs=10 ' "$log/pressure.log" || die "Incomplete pressure comparison."
    echo "Verified reuse and repeatability on $device via experimental Dozen. Check changed methods separately."
elif (( dispatch )); then
    bash scripts/test-cell-quality.sh --dispatch 2>&1 | tee "$log/dispatch.log"
    sphere_pair "$device" < "$log/dispatch.log" || die "Unconfirmed sphere pair. Discard the timings."
    grep -q '^test result: ok. 2 passed; 0 failed;' "$log/dispatch.log" || die "Missing dispatch regressions."
    grep -q '^dispatch_checks passed runs=8 ' "$log/dispatch.log" || die "Incomplete dispatch comparison."
    echo "Verified the FP64 dispatch comparison on $device via experimental Dozen."
elif (( sphere )); then
    bash scripts/test-cell-quality.sh --gpu --sphere 2>&1 | tee "$log/sphere.log"
    sphere_pair "$device" < "$log/sphere.log" || die "Unconfirmed sphere pair. Discard the timings."
    echo "Verified both FP64 sphere runs on $device via experimental Dozen."
fi

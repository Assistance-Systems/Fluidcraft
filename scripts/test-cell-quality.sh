#!/usr/bin/env bash
# Run from a Linux checkout with bash scripts/test-cell-quality.sh [--sphere] [--gpu].
# FC_CQR_EXTENDED=1 adds convection and restart checks to --gpu --sphere.
# --dispatch runs the GPU dispatch regressions and the paired FP64 sphere benchmark.
# --pressure measures intra-iteration AMG reuse, Chebyshev smoothing and mixed precision.
# Works in WSL. Never starts OpenFOAM, changes a checkout or stops a running job.
set -euo pipefail
cd "$(dirname "$0")/.."
sphere=0
gpu=0
dispatch=0
pressure=0
for option in "$@"; do
    case "$option" in
        --sphere) sphere=1 ;;
        --gpu) gpu=1 ;;
        --dispatch) dispatch=1 ;;
        --pressure) pressure=1 ;;
        *) echo "usage: bash scripts/test-cell-quality.sh [--sphere] [--gpu] | --dispatch | --pressure" >&2; exit 2 ;;
    esac
done
# Best effort. A WSL distribution cannot see jobs in every other distribution.
check_idle() {
    local busy win
    busy=$(ps -eo pid=,comm= | awk 'tolower($2) ~ /^(foamrun|foammultirun|simplefoam|pimplefoam|interfoam|rho.*foam|.*foam$|fluidcraft|flowcraft|gpu_.*bench|gpu_amg_profile|sphere_fv|rustc$|cargo$|mpirun$)/ {print}')
    if [[ -n "$busy" ]]; then
        printf 'CFD or build process in Linux, skipping this run.\n%s\n' "$busy" >&2
        exit 75
    fi
    if command -v tasklist.exe >/dev/null 2>&1; then
        win=$(tasklist.exe /NH /FO CSV 2>/dev/null | awk -F'"' 'tolower($2) ~ /^(fluidcraft|flowcraft|gpu_.*bench|gpu_amg_profile|simplefoam|pimplefoam|interfoam|foamrun|cargo|rustc)\.exe$/ {print $2, $4}') || {
            echo 'Could not check Windows processes. Check for other jobs before comparing timings.' >&2
            win=
        }
        if [[ -n "$win" ]]; then
            printf 'CFD or build process in Windows.\n%s\n' "$win" >&2
            exit 75
        fi
    fi
}
check_idle
command -v cargo >/dev/null || { echo "Install Rust in WSL first." >&2; exit 1; }
export CARGO_BUILD_JOBS="${CQR_JOBS:-2}"
export RAYON_NUM_THREADS="${CQR_THREADS:-2}"
export CARGO_TARGET_DIR="${CQR_TARGET:-$HOME/.cache/fluidcraft/cqr-target}"
export RUST_TEST_THREADS=1
unset FC_CQR_REQUIRE_DEVICE FC_CQR_SPHERE_GPU FC_CQR_GPU_AB FC_CQR_GPU_PRESSURE
logdir=$(mktemp -d "${TMPDIR:-/tmp}/fluidcraft-cqr.XXXXXXXX")
echo "Test logs: $logdir"
exec > >(tee "$logdir/run.log") 2>&1
git rev-parse HEAD || true
rustc --version
echo "Rayon threads: $RAYON_NUM_THREADS"
test_cqr() {
    check_idle
    cargo test --locked --release "$@" -- --nocapture --test-threads=1
}
if (( pressure )); then
    (( !gpu && !sphere && !dispatch )) || { echo 'Use --pressure on its own.' >&2; exit 2; }
    export FC_CQR_REQUIRE_DEVICE=1
    test_cqr -p fluidcraft-fv --features gpu --test gpu_simple pressure_options_
    check_idle
    FC_CQR_SPHERE_GPU=1 FC_CQR_GPU_PRESSURE=1 cargo test --locked --release -p fluidcraft-api --test sphere_fv cell_quality_remediation_sphere -- --ignored --exact --nocapture --test-threads=1
    exit 0
fi
if (( dispatch )); then
    (( !gpu && !sphere )) || { echo 'Use --dispatch on its own.' >&2; exit 2; }
    export FC_CQR_REQUIRE_DEVICE=1
    test_cqr -p fluidcraft-fv --features gpu --test gpu_latency dispatch_options_
    check_idle
    FC_CQR_SPHERE_GPU=1 FC_CQR_GPU_AB=1 cargo test --locked --release -p fluidcraft-api --test sphere_fv cell_quality_remediation_sphere -- --ignored --exact --nocapture --test-threads=1
    exit 0
fi
test_cqr -p fluidcraft-case --lib cell_quality_remediation
test_cqr -p fluidcraft-fv --lib remediation::tests
test_cqr -p fluidcraft-fv --test simple cell_quality_remediation
if (( sphere )); then
    check_idle
    cargo test --locked --release -p fluidcraft-api --test sphere_fv cell_quality_remediation_sphere -- --ignored --exact --nocapture --test-threads=1
fi
if (( gpu )); then
    export FC_CQR_REQUIRE_DEVICE=1
    test_cqr -p fluidcraft-fv --features gpu --test gpu_simple cell_quality_remediation_matches_cpu
    if (( sphere )); then
        check_idle
        FC_CQR_SPHERE_GPU=1 cargo test --locked --release -p fluidcraft-api --test sphere_fv cell_quality_remediation_sphere -- --ignored --exact --nocapture --test-threads=1
        if [[ ${FC_CQR_EXTENDED:-0} == 1 ]]; then
            test_cqr -p fluidcraft-fv --features gpu --lib packed_readback_splits_without_reordering
            test_cqr -p fluidcraft-fv --features gpu --test gpu_simple convection_schemes_limiter_and_correctors_are_the_cpus
            test_cqr -p fluidcraft-fv --features gpu --test gpu_transient goes_from_the_device_to_the_cpu_and_back
        fi
    fi
fi
echo "Completed the requested cell quality checks."

#!/usr/bin/env bash
# SPDX-License-Identifier: AGPL-3.0-or-later
# Run the expensive checks separately. All tests use CPU meshes and CPU flow.
set -euo pipefail
cd "$(dirname "$0")/.."
export CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-2}" RAYON_NUM_THREADS="${RAYON_NUM_THREADS:-2}"
export CARGO_PROFILE_RELEASE_LTO="${CARGO_PROFILE_RELEASE_LTO:-false}"
export CARGO_PROFILE_RELEASE_CODEGEN_UNITS="${CARGO_PROFILE_RELEASE_CODEGEN_UNITS:-16}"
unset FC_RELAX FC_FEATURE_ANGLE FC_LEAN_CAP FC_LAYER_PUSH FC_DBG_DUMP FC_DBG_SNAP FC_DBG_LEAN FC_DBG_BARE
profile="${FC_MESH_PROFILE:-release}"
mode="${1:---geometry}"
if (( $# )); then shift; fi
case "$mode" in
    --scaling) ;;
    --geometry|--transition|--laminar|--sst|--graded|--sizing|--screen|--transient|--feedback|--feedback-long|--pressure-probe)
        if (( $# )); then echo "Unexpected argument $1" >&2; exit 2; fi ;;
    *) echo 'Usage: bash scripts/test-mesh-validation.sh [--geometry | --transition | --laminar | --sst | --graded | --sizing | --screen | --transient | --feedback | --feedback-long | --pressure-probe | --scaling [--adaptive] [--no-layers] [N ...]]' >&2; exit 2 ;;
esac
if [[ "$mode" == --feedback-long ]]; then
    # Reuse the six-step pilot, then compare 120 full and 240 half steps.
    export FC_FEEDBACK_H="${FC_FEEDBACK_H:-0.5}" FC_FEEDBACK_TARGETS="${FC_FEEDBACK_TARGETS:-8}"
    export FC_MESH_DT_STAR="${FC_MESH_DT_STAR:-0.01}" FC_MESH_OUTER="${FC_MESH_OUTER:-200}"
    export FC_MESH_WARMUP="${FC_MESH_WARMUP:-2}" FC_MESH_SAMPLES="${FC_MESH_SAMPLES:-4}"
    export FC_FEEDBACK_VALIDATION="${FC_FEEDBACK_VALIDATION:-120}"
fi
export FC_MESH_REPORT
FC_MESH_REPORT="$(mktemp -d "${TMPDIR:-/tmp}/fluidcraft-validation.XXXXXXXX")"
echo "Output directory $FC_MESH_REPORT"
opts=(--profile "$profile" --locked)
test_opts=(--ignored --nocapture --test-threads=1 --exact)
{
    git rev-parse HEAD
    rustc --version
    echo "$mode $* profile=$profile jobs=$CARGO_BUILD_JOBS rayon=$RAYON_NUM_THREADS"
    case "$mode" in
        --scaling)
            cargo run "${opts[@]}" -p fluidcraft-fv --example mesh_scaling -- "$@" ;;
        --geometry)
            cargo test "${opts[@]}" -p fluidcraft-fv --test mesh_challenges --test mesh_clearance -- --nocapture --test-threads=1 ;;
        --sizing)
            cargo test "${opts[@]}" -p fluidcraft-api --test mesh_sizing -- "${test_opts[@]}" size_sphere ;;
        --screen|--transient|--feedback|--feedback-long|--pressure-probe)
            target=screen_transient_grids
            if [[ "$mode" == --transient ]]; then target=transient_sphere; fi
            if [[ "$mode" == --feedback || "$mode" == --feedback-long ]]; then target=feedback::paired_sphere; fi
            if [[ "$mode" == --pressure-probe ]]; then target=pressure_probe::sphere; fi
            cargo test "${opts[@]}" -p fluidcraft-api --test mesh_transient -- "${test_opts[@]}" "$target" ;;
        --transition)
            cargo test "${opts[@]}" -p fluidcraft-api --test mesh_transition -- "${test_opts[@]}" sphere_handoff ;;
        --laminar|--sst|--graded)
            cargo test "${opts[@]}" -p fluidcraft-api --test mesh_flow -- "${test_opts[@]}" "${mode#--}_sphere" ;;
    esac
} 2>&1 | tee "$FC_MESH_REPORT/validation.log"

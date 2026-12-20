#!/usr/bin/env bash
# SPDX-License-Identifier: AGPL-3.0-or-later
# Run from WSL or Linux. Build the mesh only, no flow iterations.
set -euo pipefail
cd "$(dirname "$0")/.."
export CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-2}"
export RAYON_NUM_THREADS="${RAYON_NUM_THREADS:-2}"
export CARGO_PROFILE_RELEASE_LTO="${CARGO_PROFILE_RELEASE_LTO:-false}"
export CARGO_PROFILE_RELEASE_CODEGEN_UNITS="${CARGO_PROFILE_RELEASE_CODEGEN_UNITS:-16}"
unset FC_RELAX FC_FEATURE_ANGLE FC_LEAN_CAP FC_LAYER_PUSH FC_DBG_DUMP FC_DBG_SNAP FC_DBG_LEAN FC_DBG_BARE
profile="${FC_MESH_PROFILE:-release}"
mode="${1:---sphere}"
case "$mode" in
    --quick|--sphere|--adaptive|--refine|--dfg|--dfg-guarded) ;;
    *) echo 'usage: bash scripts/test-mesh-transition.sh [--quick | --sphere | --adaptive | --refine | --dfg [path.msh] | --dfg-guarded]' >&2; exit 2 ;;
esac
export FC_MESH_REPORT
FC_MESH_REPORT="$(mktemp -d "${TMPDIR:-/tmp}/fluidcraft-mesh.XXXXXXXX")"
echo "Output directory $FC_MESH_REPORT"
{
    git rev-parse HEAD
    rustc --version
    echo "profile=$profile jobs=$CARGO_BUILD_JOBS rayon=$RAYON_NUM_THREADS"
    if [[ $profile == release ]]; then
        echo "lto=$CARGO_PROFILE_RELEASE_LTO units=$CARGO_PROFILE_RELEASE_CODEGEN_UNITS opt=${CARGO_PROFILE_RELEASE_OPT_LEVEL:-3}"
    fi
    cargo test --profile "$profile" --locked -p fluidcraft-mesh --lib -- quality::audit optimise::transition snap::tests layers::tests octree::tests
    case "$mode" in
        --sphere)
            cargo test --profile "$profile" --locked -p fluidcraft-api --test mesh_transition -- --ignored --exact sphere_transition --nocapture
            ;;
        --adaptive)
            cargo test --profile "$profile" --locked -p fluidcraft-mesh --test octree wall_correction
            cargo test --profile "$profile" --locked -p fluidcraft-fv --lib auto_mesh::tests::adaptive
            cargo test --profile "$profile" --locked -p fluidcraft-advisor --lib mesh_quality::tests
            cargo test --profile "$profile" --locked -p fluidcraft-api --test mesh_transition -- --ignored --exact sphere_transition --nocapture
            cargo test --profile "$profile" --locked -p fluidcraft-api --test mesh_transition -- --ignored --exact sphere_adaptive --nocapture
            cargo test --profile "$profile" --locked -p fluidcraft-api --test mesh_transition -- --ignored --exact sphere_advice --nocapture
            ;;
        --refine)
            FC_RELAX=45 cargo test --profile "$profile" --locked -p fluidcraft-api --test mesh_transition -- --ignored --exact sphere_refine --nocapture
            ;;
        --dfg|--dfg-guarded)
            flags=()
            if [[ $mode == --dfg-guarded ]]; then
                if [[ $# -ne 1 ]]; then echo 'guard mode generates its own mesh' >&2; exit 2; fi
                flags+=(--guard)
            fi
            file="${2:-$FC_MESH_REPORT/dfg.msh}"
            if [[ $# -lt 2 ]]; then
                python3 -c 'import gmsh; print("Gmsh", gmsh.__version__)'
                python3 scripts/dfg_mesh.py 0.0037 "$file" "${flags[@]}"
            fi
            cargo run --profile "$profile" --locked -p fluidcraft-mesh --example check_import -- "$file"
            ;;
    esac
} 2>&1 | tee "$FC_MESH_REPORT/run.log"

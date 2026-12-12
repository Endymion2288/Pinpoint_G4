#!/usr/bin/env bash
# HTCondor C5 worker wrapper: 4-core merge, automated V1-V4 validation, and D1-D5 publication plotting.
#
# Usage:
#   run_merge_and_plot.sh [mode]
#     mode = all (default) | merge_only | plot_only

set -eo pipefail

MODE="${1:-all}"
case "$MODE" in
    all|merge_only|plot_only) ;;
    *)
        echo "FATAL: invalid mode '$MODE' (expected: all | merge_only | plot_only)" >&2
        exit 2
        ;;
esac
STUDY="/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study"
ANALYSIS_DIR="${STUDY}/analysis"

# Source LCG_107 BEFORE set -u
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc11-opt/setup.sh
export QT_QPA_PLATFORM=offscreen
export MPLBACKEND=Agg
export EOS_MGM_URL=root://eosuser.cern.ch
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
set -u

BASE_SCRATCH="${_CONDOR_SCRATCH_DIR:-/tmp}"
WORK=$(mktemp -d "${BASE_SCRATCH}/birks_merge_plot_XXXXXX")
trap 'rm -rf "$WORK"' EXIT
export TMPDIR="$WORK"
export MPLCONFIGDIR="$WORK/mplconfig"
mkdir -p "$MPLCONFIGDIR"

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] C5 merge/plot starting (mode=${MODE}) on $(hostname)"

if [ "$MODE" = "all" ] || [ "$MODE" = "merge_only" ]; then
    MERGE_SCRIPT="${ANALYSIS_DIR}/merge_and_validate.py"
    if [ ! -r "$MERGE_SCRIPT" ]; then
        echo "FATAL: Missing merge script: $MERGE_SCRIPT" >&2
        exit 2
    fi
    echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Running merge_and_validate.py (--mode full --workers 4)..."
    python3 "$MERGE_SCRIPT" --mode full --workers 4 --tmp-dir "$WORK"

    VAL_JSON="${STUDY}/merged/validation_report.json"
    if [ ! -r "$VAL_JSON" ]; then
        echo "FATAL: Missing validation_report.json after merge!" >&2
        exit 3
    fi
    python3 - "$VAL_JSON" <<'PYEOF'
import json, sys
rep = json.load(open(sys.argv[1]))
passed = bool(rep.get("all_passed", rep.get("passed", False)))
print("Validation report all_passed =", passed)
if not passed:
    print(json.dumps(rep, indent=2), file=sys.stderr)
    sys.exit(4)
PYEOF
fi

if [ "$MODE" = "all" ] || [ "$MODE" = "plot_only" ]; then
    PLOT_SCRIPTS=(
        "plot_d1_flavour_mixture.py"
        "plot_d2_genealogy_budget.py"
        "plot_d3_microphysics.py"
        "plot_d4_e_vs_mu_birks.py"
        "plot_d5_muon_and_controls.py"
    )
    for ps in "${PLOT_SCRIPTS[@]}"; do
        FULL="${ANALYSIS_DIR}/${ps}"
        if [ ! -r "$FULL" ]; then
            echo "FATAL: Missing plot script: $FULL" >&2
            exit 5
        fi
        echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Running ${ps}..."
        python3 "$FULL"
    done
fi

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] C5 merge/plot completed cleanly (mode=${MODE})"

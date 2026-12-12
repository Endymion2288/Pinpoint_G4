#!/usr/bin/env bash
# Universal HTCondor worker wrapper for birks_flavour_study Geant4 GENIE chunks
# Used by: C1 (smoke_test.sub), C2 (stageC_nominal_40k.sub), C3 (pilot_d5_cut_step.sub)
#
# Usage:
#   run_birks_chunk.sh <run_tag> <category> <first_evt> <last_evt> <seed_last_evt> <out_dir> <range_cut_mm> <max_step_mm> <env_spec>
#
# Seed parity with scint_audit_study (events_B5.parquet):
#   CAT_ID: CC_nue=1, CC_numu=2, CC_nutau=3, NC_nu=4
#   SEED1 = 100000 + CAT_ID*10000 + FIRST_EVT
#   SEED2 = 200000 + CAT_ID*10000 + SEED_LAST_EVT + 1
#   - For C1 smoke (entries 0..24), pass SEED_LAST_EVT=249 to match Chunk-0 B5 seeds bit-for-bit.
#   - For C2 nominal (250-evt chunks) and C3 pilot (125-evt chunks), pass SEED_LAST_EVT=LAST_EVT.

set -eo pipefail

if [ "$#" -lt 9 ]; then
    echo "Usage: $0 <run_tag> <category> <first_evt> <last_evt> <seed_last_evt> <out_dir> <range_cut_mm> <max_step_mm> <env_spec>" >&2
    exit 2
fi

RUN_TAG="$1"       # e.g. SMOKE, NOM, D5_cut005, D5_cut005_step02
CATEGORY="$2"      # CC_nue | CC_numu | CC_nutau | NC_nu
FIRST_EVT="$3"     # inclusive, e.g. 0
LAST_EVT="$4"      # inclusive, e.g. 249
SEED_LAST_EVT="$5" # inclusive last_evt used for SEED2 (249 for C1 smoke; LAST_EVT for C2/C3)
OUT_DIR="$6"       # EOS destination directory
RANGE_CUT_MM="$7"  # 0 => nominal stock 0.7 mm; >0 => /run/setCut <val> mm before /run/initialize
MAX_STEP_MM="$8"   # 0 => unset (nominal); >0 => PINPOINT_SCINT_MAX_STEP_MM=<val>
ENV_SPEC="$9"      # comma/semicolon-separated extra KEY=VAL pairs, or NONE

STAGE_DIR="$(pwd)"
N_EVENTS=$(( LAST_EVT - FIRST_EVT + 1 ))
STUDY="/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study"
SLICE_FILE="/eos/home-x/xcheng/FASER/Pinpoint/scint_audit_study/manifests/genie_slices/stageC_${CATEGORY}.gfaser.root"

# Source LCG_107 BEFORE set -u
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc11-opt/setup.sh
export QT_QPA_PLATFORM=offscreen
export EOS_MGM_URL=root://eosuser.cern.ch
set -u

# Prefer binary/macro transferred into worker scratch by HTCondor; fallback to EOS build/
if [ -f "${STAGE_DIR}/pinpoint_birks" ]; then
    chmod +x "${STAGE_DIR}/pinpoint_birks" 2>/dev/null || true
    BIN="${STAGE_DIR}/pinpoint_birks"
else
    BIN="${STUDY}/build/pinpoint_birks"
fi
if [ -r "${STAGE_DIR}/geom.mac" ]; then
    GEOM_MAC="${STAGE_DIR}/geom.mac"
else
    GEOM_MAC="${STUDY}/build/macros/geom.mac"
fi

if [ ! -x "$BIN" ]; then
    echo "FATAL: pinpoint_birks executable not found: $BIN" >&2
    exit 3
fi
if [ ! -r "$GEOM_MAC" ]; then
    echo "FATAL: geom.mac not found: $GEOM_MAC" >&2
    exit 4
fi
if [ ! -r "$SLICE_FILE" ]; then
    echo "FATAL: GENIE slice not found: $SLICE_FILE" >&2
    exit 5
fi

# Exact scint_audit_study category salt and seed formula
case "$CATEGORY" in
    CC_nue)   CAT_ID=1 ;;
    CC_numu)  CAT_ID=2 ;;
    CC_nutau) CAT_ID=3 ;;
    NC_nu)    CAT_ID=4 ;;
    *)
        echo "FATAL: unknown category=$CATEGORY" >&2
        exit 6
        ;;
esac
SEED1=$(( 100000 + CAT_ID * 10000 + FIRST_EVT ))
SEED2=$(( 200000 + CAT_ID * 10000 + SEED_LAST_EVT + 1 ))

# Isolated local scratch directory with guaranteed cleanup trap
BASE_SCRATCH="${_CONDOR_SCRATCH_DIR:-/tmp}"
WORK=$(mktemp -d "${BASE_SCRATCH}/birks_${RUN_TAG}_${CATEGORY}_f${FIRST_EVT}_XXXXXX")
trap 'rm -rf "$WORK"' EXIT

mkdir -p "$WORK/run/macros" "$WORK/share/Pythia8"
ln -sfn /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc11-opt/share/Pythia8/xmldoc \
    "$WORK/share/Pythia8/xmldoc"
cp -f "$GEOM_MAC" "$WORK/run/macros/geom.mac"

# Mandatory runtime flags for birks_flavour_study
export PINPOINT_USE_INPUT_Z=1
export PINPOINT_SKIP_GDML=1
export PINPOINT_COMPACT_TRUTH=1
export PINPOINT_BIRKS_STUDY=1
export PINPOINT_BIRKS_ONLY_OUTPUT=1
unset PINPOINT_SCINT_MAX_STEP_MM || true

USE_STEP_CAP=$(python3 -c "import sys; print('1' if float(sys.argv[1]) > 0.0 else '0')" "$MAX_STEP_MM")
if [ "$USE_STEP_CAP" = "1" ]; then
    export PINPOINT_SCINT_MAX_STEP_MM="${MAX_STEP_MM}"
fi

USE_RANGE_CUT=$(python3 -c "import sys; print('1' if float(sys.argv[1]) > 0.0 else '0')" "$RANGE_CUT_MM")

if [ "$ENV_SPEC" != "NONE" ] && [ -n "$ENV_SPEC" ]; then
    IFS=',;' read -ra PAIRS <<< "$ENV_SPEC"
    for kv in "${PAIRS[@]}"; do
        [ -z "$kv" ] && continue
        export "$kv"
    done
fi

OUT_NAME="${RUN_TAG}_${CATEGORY}_f${FIRST_EVT}_l${LAST_EVT}"
LOCAL_ROOT="${WORK}/${OUT_NAME}.root"
LOCAL_TIME="${WORK}/${OUT_NAME}.time"
LOCAL_LOG="${WORK}/${OUT_NAME}.g4.log"
LOCAL_PROF="${WORK}/${OUT_NAME}.profile.json"

{
    echo "/control/execute macros/geom.mac"
    echo "/gen/select gfaser"
    echo "/gen/gfaser/inputFile ${SLICE_FILE}"
    echo "/out/fileName ${LOCAL_ROOT}"
    echo "/tracking/storeTrajectory 1"
    echo "/out/saveTrack false"
    echo "/out/saveTruthHits false"
    echo "/random/setSeeds ${SEED1} ${SEED2}"
    if [ "$USE_RANGE_CUT" = "1" ]; then
        echo "/run/setCut ${RANGE_CUT_MM} mm"
    fi
    echo "/run/initialize"
    echo "/run/beamOn ${N_EVENTS}"
} > "$WORK/run/chunk.mac"

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Starting ${OUT_NAME} (seeds=${SEED1},${SEED2}, cut=${RANGE_CUT_MM}, step=${MAX_STEP_MM}) on $(hostname)"
T_START=$(date +%s.%N)

set +e
(cd "$WORK/run" && /usr/bin/time -v -o "$LOCAL_TIME" "$BIN" chunk.mac -f "$FIRST_EVT" -l "$LAST_EVT" > "$LOCAL_LOG" 2>&1)
RC=$?
set -e

T_END=$(date +%s.%N)
if [ "$RC" -ne 0 ]; then
    echo "FATAL: pinpoint_birks exited with code $RC" >&2
    tail -n 80 "$LOCAL_LOG" >&2 || true
    exit "$RC"
fi

# On-node ROOT integrity, entry-count, seed/cut provenance, and telemetry validation
python3 - "$LOCAL_ROOT" "$LOCAL_TIME" "$LOCAL_PROF" "$BIN" \
    "$RUN_TAG" "$CATEGORY" "$FIRST_EVT" "$LAST_EVT" "$N_EVENTS" \
    "$SEED1" "$SEED2" "$RANGE_CUT_MM" "$MAX_STEP_MM" "$T_START" "$T_END" "$ENV_SPEC" <<'PYEOF'
import hashlib, json, os, re, socket, sys, time
import numpy as np
import uproot

(root_path, time_path, prof_path, bin_path,
 run_tag, category, first_s, last_s, n_exp_s,
 seed1_s, seed2_s, cut_s, step_s, t0_s, t1_s, env_spec) = sys.argv[1:]

first_evt, last_evt, n_expected = int(first_s), int(last_s), int(n_exp_s)
seed1, seed2 = int(seed1_s), int(seed2_s)
req_cut, req_step = float(cut_s), float(step_s)
t_start, t_end = float(t0_s), float(t1_s)

with uproot.open(root_path) as f:
    keys = set(k.split(";")[0] for k in f.keys())
    required = {"event", "birks_events", "genealogy_budget", "birks_dict", "unknown_procs", "sim_meta"}
    missing = sorted(required - keys)
    if missing:
        raise RuntimeError(f"Missing required ROOT objects: {missing}")
    if not any(k.startswith("BirksHists") for k in keys):
        raise RuntimeError("Missing BirksHists directory in ROOT output")

    n_evt = int(f["event"].num_entries)
    n_be = int(f["birks_events"].num_entries)
    if n_evt != n_expected or n_be != n_expected:
        raise RuntimeError(f"Entry mismatch: event={n_evt}, birks_events={n_be}, expected={n_expected}")

    evt_ids = f["event"]["evtID"].array(library="np")
    if int(evt_ids.min()) != first_evt or int(evt_ids.max()) != last_evt:
        raise RuntimeError(f"evtID range [{evt_ids.min()}, {evt_ids.max()}] != [{first_evt}, {last_evt}]")

    n_budget = int(f["genealogy_budget"].num_entries)
    n_unk = int(f["unknown_procs"].num_entries)

    sm = f["sim_meta"].arrays(library="np")
    sim_meta_out = {}
    for k, v in sm.items():
        val = v[0] if len(v) > 0 else v
        if isinstance(val, bytes):
            val = val.decode("utf-8", errors="ignore")
        elif hasattr(val, "item"):
            val = val.item()
        sim_meta_out[k] = val

    for req_key in ("birks_study_enabled", "default_range_cut_mm", "scint_max_step_mm"):
        if req_key not in sim_meta_out:
            raise RuntimeError(f"sim_meta missing required branch: {req_key}")
    if int(sim_meta_out["birks_study_enabled"]) != 1:
        raise RuntimeError(f"sim_meta birks_study_enabled={sim_meta_out['birks_study_enabled']} != 1")
    exp_cut = req_cut if req_cut > 0.0 else 0.7
    got_cut = float(sim_meta_out["default_range_cut_mm"])
    if abs(got_cut - exp_cut) > 1e-4:
        raise RuntimeError(f"sim_meta default_range_cut_mm={got_cut} != expected {exp_cut}")
    exp_step = req_step if req_step > 0.0 else 0.0
    got_step = float(sim_meta_out["scint_max_step_mm"])
    if abs(got_step - exp_step) > 1e-4:
        raise RuntimeError(f"sim_meta scint_max_step_mm={got_step} != expected {exp_step}")

user_s = sys_s = max_rss_kb = 0.0
if os.path.exists(time_path):
    txt = open(time_path).read()
    m = re.search(r"User time \(seconds\):\s*([0-9.]+)", txt)
    if m:
        user_s = float(m.group(1))
    m = re.search(r"System time \(seconds\):\s*([0-9.]+)", txt)
    if m:
        sys_s = float(m.group(1))
    m = re.search(r"Maximum resident set size \(kbytes\):\s*([0-9]+)", txt)
    if m:
        max_rss_kb = float(m.group(1))
wall_s = max(0.001, t_end - t_start)

def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as rf:
        for chunk in iter(lambda: rf.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

size_bytes = os.path.getsize(root_path)
prof = {
    "run_tag": run_tag,
    "category": category,
    "first_evt": first_evt,
    "last_evt": last_evt,
    "n_events": n_be,
    "n_budget_rows": n_budget,
    "n_unknown_procs": n_unk,
    "seed1": seed1,
    "seed2": seed2,
    "range_cut_mm": req_cut,
    "max_step_mm": req_step,
    "env_spec": env_spec,
    "binary_sha256": sha256_file(bin_path),
    "host": socket.gethostname(),
    "completed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "wall_sec": round(wall_s, 3),
    "cpu_user_sec": round(user_s, 3),
    "cpu_sys_sec": round(sys_s, 3),
    "cpu_total_sec": round(user_s + sys_s, 3),
    "cpu_sec_per_event": round((user_s + sys_s) / n_be, 4),
    "wall_sec_per_event": round(wall_s / n_be, 4),
    "peak_rss_mb": round(max_rss_kb / 1024.0, 2),
    "root_size_bytes": size_bytes,
    "bytes_per_event": round(size_bytes / n_be, 1),
    "root_sha256": sha256_file(root_path),
    "sim_meta": sim_meta_out,
}
with open(prof_path, "w") as pf:
    json.dump(prof, pf, indent=2)
print(json.dumps({k: v for k, v in prof.items() if k != "sim_meta"}))
PYEOF

# Atomic staging to EOS
mkdir -p "$OUT_DIR"
DST_ROOT="${OUT_DIR}/${OUT_NAME}.root"
DST_PROF="${OUT_DIR}/${OUT_NAME}.profile.json"
cp "$LOCAL_ROOT" "${DST_ROOT}.tmp.$$" && mv -f "${DST_ROOT}.tmp.$$" "$DST_ROOT"
cp "$LOCAL_PROF" "${DST_PROF}.tmp.$$" && mv -f "${DST_PROF}.tmp.$$" "$DST_PROF"

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Staged cleanly to ${DST_ROOT}"

#!/usr/bin/env bash
# HTCondor worker wrapper for C4 single-particle monoenergetic e-/mu- sanity guns.
#
# Verified mid-detector tungsten plate & bar-center geometry (macros/geom.mac):
#   - Tungsten plate W[54] center: z = -2367.4100 mm (spans [-2369.91, -2364.91] mm;
#     53.5 downstream W plates = 267.5 mm = 76.34 X_0 and 51 downstream scint panels = 255 mm PVT:
#     48 Fortune + 3 intermediate Pinpoint)
#   - Vertical bar 20 center:   x = +82.2500 mm (avoids 0.5 mm inter-bar gap at x = +77.0 mm)
#   - Horizontal bar 20 center: y =  -6.7500 mm (avoids 0.5 mm inter-bar gap at y = -12.0 mm)
#   - Direction: (0, 0, 1) (+z)
#
# Usage:
#   run_single_gun.sh <run_tag> <particle> <energy_gev> <n_events> <seed1> <seed2> <out_dir> <range_cut_mm> <max_step_mm>

set -eo pipefail

if [ "$#" -lt 9 ]; then
    echo "Usage: $0 <run_tag> <particle> <energy_gev> <n_events> <seed1> <seed2> <out_dir> <range_cut_mm> <max_step_mm>" >&2
    exit 2
fi

RUN_TAG="$1"       # e.g. GUN_nom_em_160GeV
PARTICLE="$2"      # e- | mu-
ENERGY_GEV="$3"    # 10 | 50 | 160 | 500 | 1000 | 2000
N_EVENTS="$4"      # 100
SEED1="$5"
SEED2="$6"
OUT_DIR="$7"       # EOS destination directory
RANGE_CUT_MM="$8"  # 0 => nominal (0.7 mm); 0.05 => fine cut
MAX_STEP_MM="$9"   # 0 => unset; 0.2 => fine step cap

STAGE_DIR="$(pwd)"
STUDY="/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study"

# Source LCG_107 BEFORE set -u
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc11-opt/setup.sh
export QT_QPA_PLATFORM=offscreen
export EOS_MGM_URL=root://eosuser.cern.ch
set -u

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

BASE_SCRATCH="${_CONDOR_SCRATCH_DIR:-/tmp}"
WORK=$(mktemp -d "${BASE_SCRATCH}/birks_gun_${RUN_TAG}_XXXXXX")
trap 'rm -rf "$WORK"' EXIT

mkdir -p "$WORK/run/macros" "$WORK/share/Pythia8"
ln -sfn /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc11-opt/share/Pythia8/xmldoc \
    "$WORK/share/Pythia8/xmldoc"
cp -f "$GEOM_MAC" "$WORK/run/macros/geom.mac"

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

LOCAL_ROOT="${WORK}/${RUN_TAG}.root"
LOCAL_TIME="${WORK}/${RUN_TAG}.time"
LOCAL_LOG="${WORK}/${RUN_TAG}.g4.log"
LOCAL_PROF="${WORK}/${RUN_TAG}.profile.json"

{
    echo "/control/execute macros/geom.mac"
    echo "/gen/select gun"
    echo "/gps/particle ${PARTICLE}"
    echo "/gps/ene/type Mono"
    echo "/gps/ene/mono ${ENERGY_GEV} GeV"
    echo "/gps/pos/type Point"
    echo "/gps/pos/centre 82.2500 -6.7500 -2367.4100 mm"
    echo "/gps/direction 0 0 1"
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
} > "$WORK/run/gun.mac"

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Starting ${RUN_TAG} (${PARTICLE} ${ENERGY_GEV} GeV x ${N_EVENTS}, cut=${RANGE_CUT_MM}, step=${MAX_STEP_MM}) on $(hostname)"
T_START=$(date +%s.%N)

set +e
(cd "$WORK/run" && /usr/bin/time -v -o "$LOCAL_TIME" "$BIN" gun.mac > "$LOCAL_LOG" 2>&1)
RC=$?
set -e

T_END=$(date +%s.%N)
if [ "$RC" -ne 0 ]; then
    echo "FATAL: pinpoint_birks gun failed with exit code $RC" >&2
    tail -n 80 "$LOCAL_LOG" >&2 || true
    exit "$RC"
fi

python3 - "$LOCAL_ROOT" "$LOCAL_TIME" "$LOCAL_PROF" "$BIN" \
    "$RUN_TAG" "$PARTICLE" "$ENERGY_GEV" "$N_EVENTS" \
    "$SEED1" "$SEED2" "$RANGE_CUT_MM" "$MAX_STEP_MM" "$T_START" "$T_END" <<'PYEOF'
import hashlib, json, os, re, socket, sys, time
import numpy as np
import uproot

(root_path, time_path, prof_path, bin_path,
 run_tag, particle, e_gev_s, n_exp_s,
 seed1_s, seed2_s, cut_s, step_s, t0_s, t1_s) = sys.argv[1:]

n_expected = int(n_exp_s)
e_gev = float(e_gev_s)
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
    be = f["birks_events"]
    n_be = int(be.num_entries)
    if n_evt != n_expected or n_be != n_expected:
        raise RuntimeError(f"Entry mismatch: event={n_evt}, birks_events={n_be}, expected={n_expected}")

    arr = be.arrays(["edep_all_mev", "vis_all_mev", "lep_em_edep_mev", "lep_em_vis_mev"], library="np")
    ed = arr["edep_all_mev"]
    vi = arr["vis_all_mev"]
    led = arr["lep_em_edep_mev"]
    lvi = arr["lep_em_vis_mev"]
    for name_a, a in (("edep_all_mev", ed), ("vis_all_mev", vi), ("lep_em_edep_mev", led), ("lep_em_vis_mev", lvi)):
        if np.any(~np.isfinite(a)):
            raise RuntimeError(f"Non-finite values in {name_a}")
    if np.any(vi < -1e-9) or np.any(vi > ed + 1e-6):
        raise RuntimeError("Birks bounds violated on edep_all_mev / vis_all_mev")
    if np.any(lvi < -1e-9) or np.any(lvi > led + 1e-6):
        raise RuntimeError("Birks bounds violated on lep_em_edep_mev / lep_em_vis_mev")

    mean_edep = float(np.mean(ed))
    mean_lep_em = float(np.mean(led))
    if mean_edep <= 0.0 or mean_lep_em <= 0.0:
        raise RuntimeError(f"Gun produced zero scintillator deposit: mean_edep={mean_edep}, mean_lep_em={mean_lep_em}")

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
    "particle": particle,
    "energy_gev": e_gev,
    "gun_pos_mm": [82.25, -6.75, -2367.41],
    "gun_dir": [0.0, 0.0, 1.0],
    "n_events": n_be,
    "n_unknown_procs": n_unk,
    "mean_edep_all_mev": round(mean_edep, 4),
    "mean_lep_em_edep_mev": round(mean_lep_em, 4),
    "ratio_lep_em_vis_over_edep": round(float(np.sum(arr["lep_em_vis_mev"]) / max(1e-12, float(np.sum(arr["lep_em_edep_mev"])))), 6),
    "seed1": seed1,
    "seed2": seed2,
    "range_cut_mm": req_cut,
    "max_step_mm": req_step,
    "binary_sha256": sha256_file(bin_path),
    "host": socket.gethostname(),
    "completed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "wall_sec": round(wall_s, 3),
    "cpu_total_sec": round(user_s + sys_s, 3),
    "peak_rss_mb": round(max_rss_kb / 1024.0, 2),
    "root_size_bytes": size_bytes,
    "root_sha256": sha256_file(root_path),
    "sim_meta": sim_meta_out,
}
with open(prof_path, "w") as pf:
    json.dump(prof, pf, indent=2)
print(json.dumps({k: v for k, v in prof.items() if k != "sim_meta"}))
PYEOF

mkdir -p "$OUT_DIR"
DST_ROOT="${OUT_DIR}/${RUN_TAG}.root"
DST_PROF="${OUT_DIR}/${RUN_TAG}.profile.json"
cp "$LOCAL_ROOT" "${DST_ROOT}.tmp.$$" && mv -f "${DST_ROOT}.tmp.$$" "$DST_ROOT"
cp "$LOCAL_PROF" "${DST_PROF}.tmp.$$" && mv -f "${DST_PROF}.tmp.$$" "$DST_PROF"

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Staged cleanly to ${DST_ROOT}"

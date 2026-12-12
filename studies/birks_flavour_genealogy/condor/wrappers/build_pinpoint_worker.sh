#!/usr/bin/env bash
# HTCondor C0 build worker: builds pinpoint_birks from isolated clone in $_CONDOR_SCRATCH_DIR,
# runs a 2-event CC_nue self-check, writes build_manifest.json, and atomically stages
# pinpoint_birks + geom.mac + build_manifest.json to EOS build/.
#
# Never touches /eos/home-x/xcheng/FASER/Pinpoint/Pinpoint_G4.

set -eo pipefail

STUDY="/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study"
SRC_REPO="${STUDY}/src/Pinpoint_G4"
OUT_BUILD="${STUDY}/build"
SLICE_NUE="/eos/home-x/xcheng/FASER/Pinpoint/scint_audit_study/manifests/genie_slices/stageC_CC_nue.gfaser.root"

# Source LCG_107 BEFORE set -u
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc11-opt/setup.sh
export QT_QPA_PLATFORM=offscreen
export EOS_MGM_URL=root://eosuser.cern.ch
set -u

if [ ! -d "$SRC_REPO/.git" ]; then
    echo "FATAL: Isolated git clone not found at $SRC_REPO" >&2
    exit 2
fi
if [ ! -r "$SLICE_NUE" ]; then
    echo "FATAL: GENIE slice not readable: $SLICE_NUE" >&2
    exit 3
fi

BASE_SCRATCH="${_CONDOR_SCRATCH_DIR:-/tmp}"
WORK=$(mktemp -d "${BASE_SCRATCH}/build_pinpoint_birks_XXXXXX")
trap 'rm -rf "$WORK"' EXIT

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Build starting on $(hostname) in $WORK"
mkdir -p "$WORK/src" "$WORK/build" "$WORK/selftest/run" "$WORK/selftest/share/Pythia8"

# Copy isolated repo into local scratch so CMake/compiler never hit EOS I/O
cp -a "$SRC_REPO" "$WORK/src/Pinpoint_G4"

GIT_SHA=$(git -C "$WORK/src/Pinpoint_G4" rev-parse HEAD)
GIT_BRANCH=$(git -C "$WORK/src/Pinpoint_G4" rev-parse --abbrev-ref HEAD)
GIT_STATUS=$(git -C "$WORK/src/Pinpoint_G4" status --porcelain)
if [ -n "$GIT_STATUS" ]; then
    GIT_DIRTY="true"
else
    GIT_DIRTY="false"
fi
echo "Source git branch=${GIT_BRANCH} sha=${GIT_SHA} dirty=${GIT_DIRTY}"

T_BUILD_START=$(date +%s.%N)
cmake -S "$WORK/src/Pinpoint_G4" -B "$WORK/build" \
    -DWITH_GEANT4_UIVIS=ON \
    -DCMAKE_BUILD_TYPE=Release
cmake --build "$WORK/build" -j4
T_BUILD_END=$(date +%s.%N)

BIN="$WORK/build/Pinpoint/pinpoint"
GEOM_MAC="$WORK/build/Pinpoint/macros/geom.mac"
if [ ! -x "$BIN" ]; then
    echo "FATAL: Built binary missing at $BIN" >&2
    exit 4
fi
if [ ! -r "$GEOM_MAC" ]; then
    echo "FATAL: geom.mac missing at $GEOM_MAC" >&2
    exit 5
fi
echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Compilation succeeded: $(ls -lh "$BIN")"

# 2-event CC_nue self-check (entries 0..1)
ln -sfn /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc11-opt/share/Pythia8/xmldoc \
    "$WORK/selftest/share/Pythia8/xmldoc"
mkdir -p "$WORK/selftest/run/macros"
cp -f "$GEOM_MAC" "$WORK/selftest/run/macros/geom.mac"

SELF_ROOT="$WORK/selftest/selftest_2evt.root"
SELF_LOG="$WORK/selftest/selftest_2evt.log"

cat > "$WORK/selftest/run/selftest.mac" <<EOF
/control/execute macros/geom.mac
/gen/select gfaser
/gen/gfaser/inputFile ${SLICE_NUE}
/out/fileName ${SELF_ROOT}
/tracking/storeTrajectory 1
/out/saveTrack false
/out/saveTruthHits false
/random/setSeeds 110000 210250
/run/initialize
/run/beamOn 2
EOF

export PINPOINT_USE_INPUT_Z=1
export PINPOINT_SKIP_GDML=1
export PINPOINT_COMPACT_TRUTH=1
export PINPOINT_BIRKS_STUDY=1
export PINPOINT_BIRKS_ONLY_OUTPUT=1
unset PINPOINT_SCINT_MAX_STEP_MM || true

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Running 2-event CC_nue self-check..."
set +e
(cd "$WORK/selftest/run" && "$BIN" selftest.mac -f 0 -l 1 > "$SELF_LOG" 2>&1)
RC=$?
set -e
if [ "$RC" -ne 0 ]; then
    echo "FATAL: 2-event self-check failed with exit code $RC" >&2
    tail -n 80 "$SELF_LOG" >&2 || true
    exit "$RC"
fi

# Validate self-check ROOT & generate build_manifest.json
G4_VER=$(geant4-config --version 2>/dev/null || echo "unknown")
ROOT_VER=$(root-config --version 2>/dev/null || echo "unknown")
GCC_VER=$(g++ --version | sed -n '1p')
CMAKE_VER=$(cmake --version | sed -n '1p')
PY_VER=$(python3 --version)

MANIFEST_LOCAL="$WORK/build_manifest.json"
python3 - "$BIN" "$SELF_ROOT" "$MANIFEST_LOCAL" \
    "$GIT_SHA" "$GIT_BRANCH" "$GIT_DIRTY" \
    "$G4_VER" "$ROOT_VER" "$GCC_VER" "$CMAKE_VER" "$PY_VER" \
    "$T_BUILD_START" "$T_BUILD_END" <<'PYEOF'
import hashlib, json, os, socket, sys, time
import numpy as np
import uproot

(bin_path, self_root, manifest_path,
 git_sha, git_branch, git_dirty,
 g4_ver, root_ver, gcc_ver, cmake_ver, py_ver,
 t0, t1) = sys.argv[1:]

with uproot.open(self_root) as f:
    keys = set(k.split(";")[0] for k in f.keys())
    required = {"birks_events", "genealogy_budget", "birks_dict", "unknown_procs", "sim_meta", "event"}
    missing = sorted(required - keys)
    if missing:
        raise RuntimeError(f"Self-check ROOT missing required objects: {missing}; got {sorted(keys)}")
    if not any(k.startswith("BirksHists") for k in keys):
        raise RuntimeError(f"Self-check ROOT missing BirksHists directory; got {sorted(keys)}")

    be = f["birks_events"]
    n_be = int(be.num_entries)
    if n_be != 2:
        raise RuntimeError(f"Self-check birks_events entries={n_be}, expected 2")

    arr = be.arrays(["edep_all_mev", "vis_all_mev", "edep_charged_mev", "vis_charged_mev", "lep_all_edep_mev"], library="np")
    ed = arr["edep_all_mev"]
    vi = arr["vis_all_mev"]
    if np.any(~np.isfinite(ed)) or np.any(~np.isfinite(vi)):
        raise RuntimeError("Self-check found NaN/Inf in edep_all_mev or vis_all_mev")
    if np.any(vi < -1e-9) or np.any(vi > ed + 1e-6):
        raise RuntimeError(f"Self-check Birks bounds violated: vis={vi}, edep={ed}")
    if float(np.sum(ed)) <= 0.0:
        raise RuntimeError("Self-check total edep_all_mev <= 0")

    n_budget = int(f["genealogy_budget"].num_entries)
    n_unk = int(f["unknown_procs"].num_entries)
    if n_unk > 0:
        unk = f["unknown_procs"].arrays(library="np")
        print("WARNING: unknown_procs non-empty in self-check:", unk)

h = hashlib.sha256()
with open(bin_path, "rb") as bf:
    for chunk in iter(lambda: bf.read(1 << 20), b""):
        h.update(chunk)

manifest = {
    "binary_name": "pinpoint_birks",
    "binary_sha256": h.hexdigest(),
    "binary_size_bytes": os.path.getsize(bin_path),
    "git_sha": git_sha,
    "git_branch": git_branch,
    "git_dirty": (git_dirty == "true"),
    "lcg_view": "/cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc11-opt/setup.sh",
    "geant4_version": g4_ver,
    "root_version": root_ver,
    "gcc_version": gcc_ver,
    "cmake_version": cmake_ver,
    "python_version": py_ver,
    "build_host": socket.gethostname(),
    "build_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "build_wall_sec": round(max(0.001, float(t1) - float(t0)), 2),
    "selftest_2evt": {
        "passed": True,
        "n_events": n_be,
        "edep_all_mev": [round(float(x), 4) for x in ed],
        "vis_all_mev": [round(float(x), 4) for x in vi],
        "lep_all_edep_mev": [round(float(x), 4) for x in arr["lep_all_edep_mev"]],
        "n_budget_rows": n_budget,
        "n_unknown_procs": n_unk,
    },
}
with open(manifest_path, "w") as mf:
    json.dump(manifest, mf, indent=2)
print(json.dumps(manifest, indent=2))
PYEOF

# Atomic staging to EOS build/
mkdir -p "$OUT_BUILD/macros"
cp "$BIN" "${OUT_BUILD}/pinpoint_birks.tmp.$$" && chmod +x "${OUT_BUILD}/pinpoint_birks.tmp.$$" && mv -f "${OUT_BUILD}/pinpoint_birks.tmp.$$" "${OUT_BUILD}/pinpoint_birks"
cp "$GEOM_MAC" "${OUT_BUILD}/macros/geom.mac.tmp.$$" && mv -f "${OUT_BUILD}/macros/geom.mac.tmp.$$" "${OUT_BUILD}/macros/geom.mac"
cp "$MANIFEST_LOCAL" "${OUT_BUILD}/build_manifest.json.tmp.$$" && mv -f "${OUT_BUILD}/build_manifest.json.tmp.$$" "${OUT_BUILD}/build_manifest.json"

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Build and self-check complete; staged to ${OUT_BUILD}"

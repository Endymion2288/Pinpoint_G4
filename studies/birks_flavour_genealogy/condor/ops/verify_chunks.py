#!/usr/bin/env python3
"""Verify completeness, profile JSON telemetry, and ROOT integrity for birks_flavour_study chunks."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List, Tuple

STUDY_EOS = Path("/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study")
CATEGORIES = ("CC_nue", "CC_numu", "CC_nutau", "NC_nu")
GUN_ENERGIES_GEV = (10, 50, 160, 500, 1000, 2000)


def expected_chunks(campaign: str) -> List[Tuple[Path, str, int]]:
    """Return list of (out_dir, base_name, expected_n_events) for a campaign."""
    out: List[Tuple[Path, str, int]] = []
    if campaign == "smoke":
        d = STUDY_EOS / "sim_outputs" / "smoke"
        for cat in CATEGORIES:
            out.append((d, f"SMOKE_{cat}_f0_l24", 25))
    elif campaign == "stageC_nominal":
        d = STUDY_EOS / "sim_outputs" / "stageC_nominal"
        for cat in CATEGORIES:
            for first in range(0, 10000, 250):
                last = first + 249
                out.append((d, f"NOM_{cat}_f{first}_l{last}", 250))
    elif campaign == "pilot_d5_cut_step":
        d = STUDY_EOS / "sim_outputs" / "pilot_d5_cut_step"
        for tag in ("D5_cut005", "D5_cut005_step02"):
            for cat in CATEGORIES:
                for first in range(0, 500, 125):
                    last = first + 124
                    out.append((d, f"{tag}_{cat}_f{first}_l{last}", 125))
    elif campaign == "single_gun_sanity":
        d = STUDY_EOS / "sim_outputs" / "single_gun_sanity"
        fine_em_counts = {500: 50, 1000: 25, 2000: 25}
        for cfg in ("nom", "fine"):
            for ptag in ("em", "mum"):
                for e_gev in GUN_ENERGIES_GEV:
                    n_exp = fine_em_counts.get(e_gev, 100) if (cfg == "fine" and ptag == "em") else 100
                    out.append((d, f"GUN_{cfg}_{ptag}_{e_gev}GeV", n_exp))
    else:
        raise ValueError(f"Unknown campaign: {campaign}")
    return out


def verify_campaign(campaign: str, check_root: bool = False) -> Dict:
    items = expected_chunks(campaign)
    missing: List[str] = []
    bad: List[Dict[str, str]] = []
    ok = 0
    total_events = 0
    total_bytes = 0
    total_cpu_sec = 0.0
    max_rss_mb = 0.0
    total_unknown_procs = 0

    uproot_mod = None
    if check_root:
        import uproot as uproot_mod  # type: ignore[no-redef]

    for out_dir, base, exp_n in items:
        root_p = out_dir / f"{base}.root"
        prof_p = out_dir / f"{base}.profile.json"
        if not root_p.is_file() or root_p.stat().st_size == 0 or not prof_p.is_file():
            missing.append(base)
            continue

        try:
            prof = json.loads(prof_p.read_text())
        except Exception as exc:
            bad.append({"chunk": base, "reason": f"corrupt profile JSON: {exc}"})
            continue

        n_ev = int(prof.get("n_events", -1))
        if n_ev != exp_n:
            bad.append({"chunk": base, "reason": f"n_events={n_ev} != expected {exp_n}"})
            continue

        sz_prof = int(prof.get("root_size_bytes", -1))
        sz_disk = root_p.stat().st_size
        if sz_prof <= 0 or sz_disk != sz_prof:
            bad.append({"chunk": base, "reason": f"size mismatch disk={sz_disk} vs prof={sz_prof}"})
            continue

        n_unk = int(prof.get("n_unknown_procs", 0))
        total_unknown_procs += n_unk

        if check_root and uproot_mod is not None:
            try:
                with uproot_mod.open(str(root_p)) as f:
                    n_be = int(f["birks_events"].num_entries)
                    if n_be != exp_n:
                        bad.append({"chunk": base, "reason": f"ROOT birks_events={n_be} != {exp_n}"})
                        continue
            except Exception as exc:
                bad.append({"chunk": base, "reason": f"uproot open failed: {exc}"})
                continue

        ok += 1
        total_events += n_ev
        total_bytes += sz_disk
        total_cpu_sec += float(prof.get("cpu_total_sec", 0.0))
        max_rss_mb = max(max_rss_mb, float(prof.get("peak_rss_mb", 0.0)))

    return {
        "campaign": campaign,
        "expected": len(items),
        "verified_ok": ok,
        "missing_count": len(missing),
        "bad_count": len(bad),
        "complete": (ok == len(items) and not missing and not bad),
        "total_events": total_events,
        "total_mb": round(total_bytes / (1024.0 * 1024.0), 2),
        "total_cpu_hours": round(total_cpu_sec / 3600.0, 3),
        "max_peak_rss_mb": round(max_rss_mb, 1),
        "total_unknown_procs": total_unknown_procs,
        "missing": missing,
        "bad": bad,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify birks_flavour_study HTCondor outputs")
    ap.add_argument(
        "--campaign",
        default="all",
        choices=("smoke", "stageC_nominal", "pilot_d5_cut_step", "single_gun_sanity", "all"),
    )
    ap.add_argument("--check-root", action="store_true", help="Open every ROOT file with uproot")
    ap.add_argument("--json", action="store_true", help="Emit JSON summary")
    args = ap.parse_args()

    campaigns = (
        ("smoke", "stageC_nominal", "pilot_d5_cut_step", "single_gun_sanity")
        if args.campaign == "all"
        else (args.campaign,)
    )
    reports = [verify_campaign(c, check_root=args.check_root) for c in campaigns]

    if args.json:
        print(json.dumps(reports, indent=2))
    else:
        for r in reports:
            status = "PASS" if r["complete"] else "INCOMPLETE"
            print(
                f"[{status:10s}] {r['campaign']:18s}: {r['verified_ok']:3d}/{r['expected']:3d} chunks | "
                f"evts={r['total_events']:5d} | size={r['total_mb']:6.1f} MB | "
                f"CPU={r['total_cpu_hours']:6.2f} h | maxRSS={r['max_peak_rss_mb']:6.1f} MB | "
                f"unkProcs={r['total_unknown_procs']}"
            )
            if r["missing"]:
                preview = ", ".join(r["missing"][:10])
                more = f" (+{len(r['missing']) - 10} more)" if len(r["missing"]) > 10 else ""
                print(f"  Missing ({len(r['missing'])}): {preview}{more}")
            if r["bad"]:
                for b in r["bad"][:10]:
                    print(f"  BAD {b['chunk']}: {b['reason']}")

    return 0 if all(r["complete"] for r in reports) else 1


if __name__ == "__main__":
    sys.exit(main())

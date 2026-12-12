#!/usr/bin/env python3
"""Select the healthiest, least-loaded CERN HTCondor bigbird schedd."""

import argparse
import json
import subprocess
import sys
from typing import Dict, List, Optional

BLACKLIST = {
    "bigbird21.cern.ch",
    "bigbird08.cern.ch",
    "bigbird13.cern.ch",
    "bigbird14.cern.ch",
    "bigbird17.cern.ch",
    "bigbird26.cern.ch",
    "bigbird28.cern.ch",
    "bigbird101.cern.ch",
    "bigbird103.cern.ch",
}

PREFERRED_ORDER = {
    "bigbird20.cern.ch": 0,
    "bigbird16.cern.ch": 1,
    "bigbird11.cern.ch": 2,
    "bigbird23.cern.ch": 3,
    "bigbird24.cern.ch": 4,
    "bigbird18.cern.ch": 5,
    "bigbird15.cern.ch": 6,
}


def query_schedds() -> List[Dict]:
    """Query condor_status -schedd and return parsed bigbird entries."""
    cmd = [
        "condor_status",
        "-schedd",
        "-af",
        "Name",
        "TotalRunningJobs",
        "TotalIdleJobs",
        "TotalHeldJobs",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
    if proc.returncode != 0:
        raise RuntimeError(f"condor_status failed: {proc.stderr.strip()}")

    results = []
    for line in proc.stdout.splitlines():
        parts = line.split()
        if len(parts) < 4:
            continue
        name = parts[0]
        if not name.startswith("bigbird") or not name.endswith(".cern.ch"):
            continue
        try:
            running = int(parts[1])
            idle = int(parts[2])
            held = int(parts[3])
        except ValueError:
            continue
        results.append(
            {
                "name": name,
                "running": running,
                "idle": idle,
                "held": held,
                "blacklisted": name in BLACKLIST,
                "healthy": (
                    name not in BLACKLIST and held <= 150 and idle <= 25000
                ),
                "score": idle + 2 * running + 50 * held,
                "preferred_rank": PREFERRED_ORDER.get(name, 99),
            }
        )
    return results


def ping_schedd(name: str) -> bool:
    """Verify WRITE authorization on the candidate schedd."""
    try:
        proc = subprocess.run(
            ["condor_ping", "-name", name, "WRITE"],
            capture_output=True,
            text=True,
            timeout=15,
        )
        return proc.returncode == 0 and "succeeded" in proc.stdout
    except subprocess.TimeoutExpired:
        return False


def pick_best_schedd(verify_ping: bool = True, exclude: Optional[set] = None) -> Dict:
    """Pick the healthiest schedd, preferring bigbird20 when healthy."""
    exclude = exclude or set()
    schedds = query_schedds()
    candidates = [s for s in schedds if s["healthy"] and s["name"] not in exclude]
    if not candidates:
        candidates = [
            s
            for s in schedds
            if not s["blacklisted"] and s["name"] not in exclude
        ]
    candidates.sort(key=lambda s: (s["preferred_rank"], s["score"]))

    for cand in candidates:
        if not verify_ping or ping_schedd(cand["name"]):
            return cand

    if verify_ping:
        raise RuntimeError(
            f"All {len(candidates)} candidate bigbird schedds failed condor_ping WRITE verification"
        )
    raise RuntimeError("No healthy bigbird schedds available")


def main() -> int:
    parser = argparse.ArgumentParser(description="Select healthy CERN HTCondor schedd")
    parser.add_argument("--json", action="store_true", help="Print JSON output")
    parser.add_argument("--list", action="store_true", help="List all bigbird schedds")
    parser.add_argument("--no-ping", action="store_true", help="Skip condor_ping check")
    parser.add_argument("--check", type=str, help="Validate a specific schedd name")
    args = parser.parse_args()

    schedds = query_schedds()
    if args.check:
        match = [s for s in schedds if s["name"] == args.check]
        if not match:
            print(f"ERROR: schedd {args.check} not found", file=sys.stderr)
            return 2
        info = match[0]
        info["ping_ok"] = True if args.no_ping else ping_schedd(args.check)
        if args.json:
            print(json.dumps(info, indent=2))
        else:
            print(
                f"{info['name']} healthy={info['healthy']} blacklisted={info['blacklisted']} "
                f"run={info['running']} idle={info['idle']} held={info['held']} ping_ok={info['ping_ok']}"
            )
        return 0 if (info["healthy"] and info["ping_ok"]) else 1

    if args.list:
        schedds.sort(key=lambda s: (not s["healthy"], s["preferred_rank"], s["score"]))
        if args.json:
            print(json.dumps(schedds, indent=2))
        else:
            for s in schedds:
                tag = "OK" if s["healthy"] else ("BLK" if s["blacklisted"] else "BUSY")
                print(
                    f"{s['name']:20s} [{tag:4s}] run={s['running']:5d} "
                    f"idle={s['idle']:6d} held={s['held']:4d} score={s['score']}"
                )
        return 0

    best = pick_best_schedd(verify_ping=not args.no_ping)
    if args.json:
        print(json.dumps(best, indent=2))
    else:
        print(best["name"])
    return 0


if __name__ == "__main__":
    sys.exit(main())

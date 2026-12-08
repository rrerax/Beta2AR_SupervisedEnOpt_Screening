"""Wait for Stage A to finish, extract features, and apply the pre-declared rule.

Why this exists: docking writes poses one at a time and the watcher is optional, so
the two steps after docking (feature extraction, then the four-model comparison)
have to be started by something that knows when the last pose landed. Running
either of them early silently evaluates a partial panel, which is the failure mode
that would make a verdict meaningless.

The rule itself is not in this file. It is imported from pilot_protocol.py by
run_pilot_comparison.py, so nothing here can move a threshold after seeing a
number.

Usage:
    python finalize_pilot.py [--expected 1000] [--poll 60]
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
POSES = HERE / "work" / "poses"
PY = sys.executable
CONFS = [
    "inactive_carazolol_2RH1",
    "inactive_carazolol_5D5A",
    "active_gs_complex_3SN6",
    "active_bi167107_4LDE",
    "active_hbi_4LDL",
]


def count_poses() -> dict[str, int]:
    out = {}
    for c in CONFS:
        d = POSES / c
        out[c] = len(list(d.glob("*.pdbqt"))) if d.exists() else 0
    return out


def balanced(counts: dict[str, int]) -> bool:
    """Stage A is done only when every conformation has the same count.

    A ligand's five poses are launched one after another, so an unbalanced count
    means the queue is mid-ligand and the panel is not complete.
    """
    values = set(counts.values())
    return len(values) == 1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--expected", type=int, default=1000)
    ap.add_argument("--poll", type=int, default=60)
    args = ap.parse_args()

    per_conf_target = args.expected // len(CONFS)

    while True:
        counts = count_poses()
        total = sum(counts.values())
        print(f"[{time.strftime('%H:%M:%S')}] poses {total}/{args.expected}  " +
              " ".join(f"{k.split('_')[-1]}={v}" for k, v in counts.items()), flush=True)
        if all(v >= per_conf_target for v in counts.values()) and balanced(counts):
            break
        time.sleep(args.poll)

    # One extra pause so any pose file being written is closed before parsing.
    time.sleep(20)

    print("\n=== extracting contact features ===", flush=True)
    r = subprocess.run([PY, str(HERE / "extract_pilot_features.py")], cwd=HERE)
    if r.returncode != 0:
        print("feature extraction failed; stopping before the comparison", flush=True)
        return 1

    print("\n=== applying the pre-declared rule ===", flush=True)
    r = subprocess.run([PY, str(HERE / "run_pilot_comparison.py")], cwd=HERE)
    return r.returncode


if __name__ == "__main__":
    sys.exit(main())

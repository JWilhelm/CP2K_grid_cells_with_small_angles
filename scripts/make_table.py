#!/usr/bin/env python3
"""Table of all test cases: cell angle, direct sum, max. rel. deviation of CPU and REF backend
for the current CP2K master and the PR (collocate and integrate tasks of direct_sum.py scan)."""
import re
from pathlib import Path

def parse(path, backend):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"== (\w+) (collocate|integrate)_(\d+\.\d)", line)
        if not m or m.group(1) != backend:
            continue
        if "nan" in line or "rel diff: inf" in line or "rel_diff: inf" in line:
            v = "NaN/Inf"
        else:
            v = "%.1e" % float(re.search(r"Max rel diff: (\S+)", line).group(1))
        if "FE_OVERFLOW" in line:
            v += " (overflow flag)"
        out[(m.group(2), float(m.group(3)))] = v
    return out

hab = {float(l.split()[1]): float(l.split()[3]) for l in Path("outputs/scan_direct_sum.txt").read_text().splitlines()
       if l.startswith("alpha")}
cols = {"master CPU": parse("outputs/scancpu_master.txt", "cpu"), "master REF": parse("outputs/scanref_master.txt", "ref"),
        "PR CPU": parse("outputs/scancpu_pr.txt", "cpu"), "PR REF": parse("outputs/scanref_pr.txt", "ref")}
rows = ["| angle (deg) | task | direct sum hab | " + " | ".join(cols) + " |", "|---" * (3 + len(cols)) + "|"]
for a in sorted(hab):
    for task in ("collocate", "integrate"):
        rows.append(f"| {a:.1f} | {task} | {hab[a]:.6f} | " + " | ".join(c[(task, a)] for c in cols.values()) + " |")
Path("table_all_angles.md").write_text("Max. relative deviation from the direct sum (grid values for collocate; hab, forces, virial for integrate).\n\n" + "\n".join(rows) + "\n")
for k, c in cols.items():
    bad = sum(1 for v in c.values() if v.startswith("NaN"))
    flag = sum(1 for v in c.values() if "overflow" in v)
    print(f"{k}: NaN/Inf in {bad} of {len(c)}, overflow flag in {flag}, max finite dev {max(float(v.split()[0]) for v in c.values() if not v.startswith('NaN')):.1e}")

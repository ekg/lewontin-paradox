#!/usr/bin/env python3
"""Validate an all-sites PSMC pilot against the independently measured pi.

PSMC on all sites estimates theta = 4*Ne*mu from heterozygosity over the window
sequence. For a pseudohaplotype pair that is the same quantity as pi_snv from the
PAF (mismatches / aligned target bases), so theta/pi_snv is a mutation-rate-free
check on the fit. The gate for the all-sites run is theta/pi_snv in [0.6, 1.4]
for at least 4 of 5 pilot species. GC-conserving sites fail this badly (theta off
by up to 1000x), all sites pass, which is why all sites is the mode that ships.

    validate_psmc_allsites_pilot.py --tasks psmc_tasks_pilot.tsv --outdir results/vgp500/v1/psmc

Writes <outdir>/pilot_allsites_validation.tsv and .json; exits 1 if the gate fails.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LO, HI, MIN_PASS = 0.6, 1.4, 4


def read_theta(ne_tsv: Path) -> float:
    """theta column of the stage-3 aggregate (median over usable windows)."""
    with ne_tsv.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            return float(row["theta"])
    raise ValueError(f"no data rows in {ne_tsv}")


def read_windows(ne_tsv: Path) -> tuple[int, int]:
    with ne_tsv.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            return int(row["n_used"]), int(row["n_total"])
    raise ValueError(f"no data rows in {ne_tsv}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tasks", default=str(ROOT / "results/vgp500/v1/psmc_tasks_pilot.tsv"))
    ap.add_argument("--outdir", default=str(ROOT / "results/vgp500/v1/psmc"))
    ap.add_argument("--pi-table", default=str(ROOT / "results/vgp500/v1/pi_per_pair_qc.tsv"))
    ap.add_argument("--mode", default="all")
    ap.add_argument("--lo", type=float, default=LO)
    ap.add_argument("--hi", type=float, default=HI)
    ap.add_argument("--min-pass", type=int, default=MIN_PASS)
    args = ap.parse_args(argv)

    outdir = Path(args.outdir)
    pi_table: dict[str, dict[str, str]] = {}
    with open(args.pi_table) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            pi_table[row["pair_id"]] = row

    rows = []
    for line in Path(args.tasks).read_text().splitlines():
        if not line.strip():
            continue
        key = line.split("\t")[0]
        ne_tsv = outdir / key / f"{key}.{args.mode}.ne.tsv"
        rec = {"key": key, "species": pi_table.get(key, {}).get("species", "?")}
        if not ne_tsv.exists():
            rec.update(theta=None, pi_snv=float(pi_table[key]["pi_snv_mean"]),
                       ratio=None, passed=False, note="no stage-3 aggregate")
            rows.append(rec)
            continue
        theta = read_theta(ne_tsv)
        n_used, n_total = read_windows(ne_tsv)
        pi_snv = float(pi_table[key]["pi_snv_mean"])
        ratio = theta / pi_snv if pi_snv else float("nan")
        rows.append({
            "key": key,
            "species": rec["species"],
            "theta": theta,
            "pi_snv": pi_snv,
            "ratio": ratio,
            "passed": args.lo <= ratio <= args.hi,
            "windows_used": n_used,
            "windows_total": n_total,
            "note": "",
        })

    failed = [r for r in rows if not r["passed"]]
    n_pass = len(rows) - len(failed)
    ok = n_pass >= args.min_pass

    tsv = outdir / "pilot_allsites_validation.tsv"
    cols = ["key", "species", "theta", "pi_snv", "ratio", "passed",
            "windows_used", "windows_total", "note"]
    with tsv.open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(
                f"{r[c]:.6g}" if isinstance(r.get(c), float) else str(r.get(c, ""))
                for c in cols) + "\n")

    summary = {
        "mode": args.mode,
        "tasks": str(args.tasks),
        "band": [args.lo, args.hi],
        "n_species": len(rows),
        "n_pass": n_pass,
        "min_pass": args.min_pass,
        "gate_passed": ok,
        "per_species": rows,
    }
    js = outdir / "pilot_allsites_validation.json"
    js.write_text(json.dumps(summary, indent=2) + "\n")

    for r in rows:
        ratio = "NA" if r.get("ratio") is None else f"{r['ratio']:.3f}"
        print(f"{'PASS' if r['passed'] else 'FAIL'} {r['key']} {r['species']}: "
              f"theta={r.get('theta')} pi={r.get('pi_snv'):.6g} ratio={ratio} "
              f"windows={r.get('windows_used')}/{r.get('windows_total')}")
    print(f"\n{n_pass}/{len(rows)} species in [{args.lo}, {args.hi}] "
          f"(need {args.min_pass}) -> {'GATE PASSED' if ok else 'GATE FAILED'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

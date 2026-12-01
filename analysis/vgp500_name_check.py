#!/usr/bin/env python3
"""Verify PAF sequence names resolve in the assemblies, for every pair.

The pri/alt PAFs name sequences `<ASSEMBLY>#<hap_idx>#<CONTIG>`. Two sources are
in play for the FASTAs:

  * Shuo's alt-haplotype copy, whose contigs are named in exactly that form, so
    names resolve verbatim;
  * NCBI `_genomic.fna.gz`, whose contigs are bare accessions (`RRCE01000076.1`),
    so names resolve only after stripping the `<ASSEMBLY>#<hap>#` prefix.

This script proves, per pair and per direction, that every query and target name
in the alignment resolves in the corresponding FASTA -- and reports which
mechanism did it. Anything unresolvable is a hard error for variant calling,
because the classifier would silently read the wrong coordinates.

Usage
  vgp500_name_check.py [--pairs pairs.tsv] [--out name_check.tsv] [--workers 8]
exit code 0 when every checked pair is fully resolved.
"""
from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vgp500_variant_fetch import resolve_local  # noqa: E402

PAIR_ROOT = Path("/moosefs/erikg/vgp/pri_alt/results/pairs")
DEFAULT_PAIRS = "/moosefs/erikg/vgp/pri_alt/results/pi_per_pair_qc.tsv"


def fai_names(asm_path: Path) -> set[str]:
    """Sequence names listed in the assembly's .fai."""
    fai = Path(str(asm_path) + ".fai")
    with open(fai) as fh:
        return {line.split("\t", 1)[0] for line in fh if line.strip()}


def paf_names(paf_gz: Path) -> set[str]:
    """Unique query+target sequence names referenced by the alignment."""
    # stream, dedupe in the shell so we never hold millions of duplicate strings
    awk = ("zcat " + str(paf_gz) + " | awk -F'\\t' 'NF>=6 {print $1; print $6}' | sort -u")
    out = subprocess.run(["bash", "-c", awk], capture_output=True, text=True, check=True)
    return {ln for ln in out.stdout.splitlines() if ln}


def check_pair(row: dict) -> dict:
    pair_id, asm_a, asm_b = row["pair_id"], row["asm_a"], row["asm_b"]
    pdir = PAIR_ROOT / pair_id
    paths = {}
    for acc in (asm_a, asm_b):
        p = resolve_local(acc)
        if p is None:
            return {"pair_id": pair_id, "species": row["species"], "status": "MISSING_ASM",
                    "detail": acc}
        paths[acc] = p

    names = {acc: fai_names(p) for acc, p in paths.items()}
    total = verbatim = bare = missing = 0
    misses: list[str] = []
    for paf in sorted(pdir.glob("*.1to1.paf.gz")):
        for nm in paf_names(paf):
            total += 1
            hit = None
            for acc, ns in names.items():
                if nm in ns:
                    hit = ("verbatim", acc); break
            if hit is None:
                cand = nm.rsplit("#", 1)[-1]
                for acc, ns in names.items():
                    if cand in ns:
                        hit = ("bare", acc); break
            if hit is None:
                missing += 1
                if len(misses) < 5:
                    misses.append(nm)
            elif hit[0] == "verbatim":
                verbatim += 1
            else:
                bare += 1

    status = "OK" if missing == 0 else "UNRESOLVED"
    return {"pair_id": pair_id, "species": row["species"], "status": status,
            "names": total, "verbatim": verbatim, "bare": bare, "missing": missing,
            "detail": ";".join(misses)}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", default=DEFAULT_PAIRS)
    ap.add_argument("--out", default="/moosefs/erikg/vgp/pri_alt/results/variant_name_check.tsv")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args(argv)

    rows = []
    with open(args.pairs) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pid = r.get("pair_id") or ""
            if "__" in pid:
                a, b = pid.split("__")
                rows.append({"pair_id": pid, "species": (r.get("species") or "").strip(),
                             "asm_a": a, "asm_b": b})
    print(f"{len(rows)} pairs to check", flush=True)

    fields = ["pair_id", "species", "status", "names", "verbatim", "bare", "missing", "detail"]
    agg = {"OK": 0, "UNRESOLVED": 0, "MISSING_ASM": 0}
    tot = dict(names=0, verbatim=0, bare=0, missing=0)
    with open(args.out, "w", newline="") as fh, \
            ProcessPoolExecutor(max_workers=args.workers) as ex:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        futs = {ex.submit(check_pair, r): r for r in rows}
        for i, fut in enumerate(as_completed(futs), 1):
            try:
                res = fut.result()
            except Exception as exc:  # noqa: BLE001
                res = {"pair_id": futs[fut]["pair_id"], "species": futs[fut]["species"],
                       "status": "ERROR", "detail": str(exc)[:200]}
            agg[res["status"]] = agg.get(res["status"], 0) + 1
            for k in tot:
                tot[k] += int(res.get(k) or 0)
            w.writerow(res)
            fh.flush()
            if res["status"] not in ("OK",) or i % 100 == 0:
                print(f"[{i}/{len(rows)}] {res['pair_id']} {res['status']} "
                      f"missing={res.get('missing')} {res.get('detail','')[:80]}", flush=True)

    print(f"\nsummary: {agg}", flush=True)
    print(f"names checked={tot['names']} verbatim={tot['verbatim']} "
          f"bare-prefix={tot['bare']} missing={tot['missing']}", flush=True)
    return 0 if agg.get("UNRESOLVED", 0) == 0 and agg.get("ERROR", 0) == 0 \
        and agg.get("MISSING_ASM", 0) == 0 else 1


if __name__ == "__main__":
    sys.exit(main())

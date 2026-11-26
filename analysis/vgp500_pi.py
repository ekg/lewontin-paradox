#!/usr/bin/env python3
"""VGP-500 pri/alt heterozygosity: exact 1:1 enforcement + cg-based pi estimation.

Inputs are the GenomeArk pri-vs-alt alignment wave:
  s3://genomeark/working/staging/all_vs_all_alignments/pri_alt/raw/
one PAF per direction per pair (query_acc_vs_target_acc.paf.gz, cg:Z cigars).

Per pair, both directions are processed independently ("use both directions of
the alignment for consistency"): the repo's exact bidirectional depth-one
enforcement (enforce_exact_paf_multiplicity) cleans each direction, and pi is
computed from the retained cg:Z cigars.  The two per-direction estimates and
their relative discrepancy are reported; the pair-level value is the mean.

Policy knobs (recorded in every result JSON):
  mask_x_run  runs of >= this many consecutive X (mismatches) inside a cg cigar
              are excluded from numerator AND denominator — approximate N-gap /
              collapsed-paralog insulation for pairs whose assemblies are not
              locally available for bed-level exclusion.  0 disables.  Masked
              columns are counted and reported, never silently dropped.

Everything is idempotent and resumable: a pair with a digest-complete
.complete.json is skipped; results carry SHA-256 of both input alignments.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import hashlib
import json
import os
import re
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from analysis.vgp_10_pilot import (  # noqa: E402
    enforce_exact_paf_multiplicity,
    parse_paf,
    sha256_file,
)

CG_TOKEN = re.compile(r"(\d+)([=XIDNSHP])")


def pi_from_paf(paf_plain: Path, mask_x_run: int) -> dict[str, object]:
    """Exact-1:1 enforcement + cg-op census on one direction."""
    stats = enforce_exact_paf_multiplicity(str(paf_plain), str(paf_plain) + ".1to1.paf")
    records = parse_paf(str(paf_plain) + ".1to1.paf")
    matches = mism = ins = dele = masked_cols = masked_runs = 0
    for record in records:
        cigar = next(tag[5:] for tag in record.tags if tag.startswith("cg:Z:"))
        run_x = 0
        for count, op in CG_TOKEN.findall(cigar):
            count = int(count)
            if op == "X":
                if mask_x_run and run_x + count >= mask_x_run:
                    # whole run breaches the threshold: mask this token and
                    # everything already accumulated in the open run
                    masked_cols += count + (run_x if run_x and run_x < mask_x_run else 0)
                    masked_runs += 1
                    run_x = -count  # keep the run open for subsequent X tokens
                    continue
                run_x = 0 if run_x < 0 else run_x + count
                mism += count
            else:
                run_x = 0
                if op == "=":
                    matches += count
                elif op == "I":
                    ins += count
                elif op == "D":
                    dele += count
    target_cols = matches + mism + dele
    return {
        "native_records": stats["native_records"],
        "retained_records": stats["retained_records"],
        "matches": matches,
        "mismatches": mism,
        "insertions": ins,
        "deletions": dele,
        "masked_columns": masked_cols,
        "masked_runs": masked_runs,
        "target_cols": target_cols,
        "pi_snv": (mism / target_cols) if target_cols else None,
        "pi_indel": ((ins + dele) / target_cols) if target_cols else None,
        "pi_total": ((mism + ins + dele) / target_cols) if target_cols else None,
    }


def decompress_to(path_gz: Path, dest: Path) -> None:
    with gzip.open(path_gz, "rt", encoding="utf-8") as src, open(dest, "w", encoding="utf-8") as out:
        for line in src:
            out.write(line)


def gzip_file(src: Path, dest_gz: Path) -> None:
    with open(src, "rb") as f_in, gzip.open(dest_gz, "wb", compresslevel=6) as f_out:
        for chunk in iter(lambda: f_in.read(1024 * 1024), b""):
            f_out.write(chunk)


def run_pair(pair_id: str, direction_files: dict[str, Path], out_dir: Path, mask_x_run: int) -> dict[str, object]:
    out_dir.mkdir(parents=True, exist_ok=True)
    complete = out_dir / ".complete.json"
    if complete.exists():
        return json.loads(complete.read_text())
    per_direction: dict[str, object] = {}
    for direction, path_gz in sorted(direction_files.items()):
        with tempfile.TemporaryDirectory(prefix=f"vgp500-{pair_id}-") as tmp:
            tmp_path = Path(tmp)
            plain = tmp_path / (path_gz.stem)
            decompress_to(path_gz, plain)
            result = pi_from_paf(plain, mask_x_run)
            enforced = Path(str(plain) + ".1to1.paf")
            gzip_file(enforced, out_dir / f"{pair_id}.{direction}.1to1.paf.gz")
        result["input_sha256"] = sha256_file(path_gz)
        result["input_path"] = str(path_gz)
        per_direction[direction] = result
    pis = [r["pi_snv"] for r in per_direction.values() if r["pi_snv"] is not None]
    tot = [r["pi_total"] for r in per_direction.values() if r["pi_total"] is not None]
    payload = {
        "schema_version": "vgp500-pi-v1",
        "pair_id": pair_id,
        "mask_x_run": mask_x_run,
        "directions": sorted(direction_files),
        "per_direction": per_direction,
        "pi_snv_mean": sum(pis) / len(pis) if pis else None,
        "pi_total_mean": sum(tot) / len(tot) if tot else None,
        "direction_discrepancy_snv": (
            (max(pis) - min(pis)) / (sum(pis) / len(pis)) if len(pis) == 2 and all(pis) else None
        ),
        "direction_coverage": "both" if len(pis) == 2 else "single",
    }
    result_path = out_dir / f"{pair_id}.pi.json"
    result_path.write_text(json.dumps(payload, sort_keys=True, indent=1))
    complete.write_text(json.dumps({**payload, "result_sha256": sha256_file(result_path)}, sort_keys=True))
    return payload


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run")
    ap.add_argument("--inventory", required=True, help="pair_inventory.tsv from the bucket listing")
    ap.add_argument("--raw-dir", required=True, help="local directory holding the raw .paf.gz wave")
    ap.add_argument("--out-root", required=True)
    ap.add_argument("--mask-x-run", type=int, default=20)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--limit", type=int, default=0, help="process at most N pairs (0 = all present)")
    args = ap.parse_args(argv)

    inventory = Path(args.inventory)
    raw_dir = Path(args.raw_dir)
    out_root = Path(args.out_root)
    out_root.mkdir(parents=True, exist_ok=True)
    summary_path = out_root / "summary.tsv"

    tasks: list[tuple[str, dict[str, Path]]] = []
    with inventory.open() as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            a, b, files = fields[idx["acc_a"]], fields[idx["acc_b"]], fields[idx["files"]]
            if not files or files == "-":
                continue
            pair_id = f"{a}__{b}"
            done = (out_root / "pairs" / pair_id / ".complete.json").exists()
            direction_files: dict[str, Path] = {}
            first = min(a, b)  # direction keys are pair-relative, not GCA/GCF-relative:
            # GCA-vs-GCA pairs (half the wave) would otherwise collapse both
            # files onto one key and silently drop a direction.
            for fname in files.split(";"):
                local = raw_dir / fname
                if not local.exists():
                    break
                q = fname.split("_vs_")[0]
                direction = "a_as_query" if q == first else "b_as_query"
                direction_files[direction] = local
            if direction_files and not done:
                tasks.append((pair_id, direction_files))
    if args.limit:
        tasks = tasks[: args.limit]
    print(f"pairs ready to process: {len(tasks)} (jobs={args.jobs}, mask_x_run={args.mask_x_run})", file=sys.stderr)

    rows: list[str] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(run_pair, pid, files, out_root / "pairs" / pid, args.mask_x_run): pid
                   for pid, files in tasks}
        for future in concurrent.futures.as_completed(futures):
            pid = futures[future]
            try:
                payload = future.result()
            except Exception as exc:  # noqa: BLE001
                print(f"FAIL {pid}: {exc}", file=sys.stderr)
                rows.append(f"{pid}\tFAIL\t{exc}")
                continue
            pd = payload["per_direction"]
            rows.append("\t".join(map(str, [
                pid,
                payload["direction_coverage"],
                payload["pi_snv_mean"],
                payload["pi_total_mean"],
                payload["direction_discrepancy_snv"],
                json.dumps(pd.get("alt_as_query", {}).get("retained_records", "-")),
                json.dumps(pd.get("pri_as_query", {}).get("retained_records", "-")),
                payload["mask_x_run"],
            ])))
            print(f"DONE {pid} pi_snv={payload['pi_snv_mean']}", file=sys.stderr)
    if rows:
        with summary_path.open("a") as fh:
            if summary_path.stat().st_size == 0:
                fh.write("pair_id\tdirection_coverage\tpi_snv_mean\tpi_total_mean\tdirection_discrepancy_snv\tretained_alt_q\tretained_pri_q\tmask_x_run\n")
            fh.write("\n".join(rows) + "\n")
    print(f"processed {len(rows)} pairs -> {summary_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

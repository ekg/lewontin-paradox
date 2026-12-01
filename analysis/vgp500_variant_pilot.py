#!/usr/bin/env python3
"""Pilot harness: site-class-resolved heterozygosity across a set of VGP pairs.

For each pair it resolves both assembly accessions on the NCBI FTP, downloads
and indexes the genomic FASTA, runs the variant classifier over both alignment
directions, validates the mismatch/match/column totals against the committed
`.complete.json`, and appends one row per direction to a TSV. Resumable: a pair
already present in the output is skipped.

The FASTA must be the *accessioned* assembly: the pri/alt alignments were built
from NCBI-distributed contigs, so PAF sequence names have the form
`<ASSEMBLY>#<hap_idx>#<CONTIG>`. GenomeArk's curated haplotypes use different
(SUPER_1-style) names and are the wrong input.

Usage
  vgp500_variant_pilot.py --pairs pairs.tsv --out out.tsv [--workers 1]
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import shutil
import subprocess
import sys
import urllib.request
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vgp500_variant_classes import classify_direction  # noqa: E402
from vgp500_variant_fetch import resolve_local  # noqa: E402

ASM_ROOT = Path("/moosefs/erikg/vgp/pri_alt/asm_ncbi")
PLAIN_ROOT = Path("/moosefs/erikg/vgp/pri_alt/asm_plain")
PAIR_ROOT = Path("/moosefs/erikg/vgp/pri_alt/results/pairs")
FIELDS = [
    "pair_id", "species", "direction", "asm_query", "asm_target",
    "mismatches", "matches", "target_cols", "pi_snv",
    "gc_changing", "gc_conserving", "classified", "unclassified",
    "cpg_mismatches", "f_gc_changing", "pi_gc_changing", "pi_gc_conserving",
    "masked_runs", "n_AC", "n_AG", "n_AT", "n_CG", "n_CT", "n_GT", "validated",
]


def ncbi_dir(acc: str) -> str:
    """Resolve the NCBI FTP subdirectory for an assembly accession."""
    stem = acc.split(".")[0]
    digits = stem.replace("GCA_", "").replace("GCF_", "")
    kind = "GCA" if stem.startswith("GCA") else "GCF"
    parts = [digits[i:i + 3] for i in range(0, len(digits), 3)]
    parent = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{kind}/" + "/".join(parts) + "/"
    with urllib.request.urlopen(parent, timeout=120) as fh:
        html = fh.read().decode("utf-8", "replace")
    hits = sorted({m for m in re.findall(rf"{re.escape(acc)}_[A-Za-z0-9._-]+", html)})
    hits = [h for h in hits if not h.endswith((".md5", ".txt", ".json"))]
    if not hits:
        raise RuntimeError(f"no NCBI directory for {acc} at {parent}")
    return parent + hits[0] + "/"


def ensure_plain(path: Path) -> Path:
    """Return a plain, faidx'd FASTA for `path`, decompressing if necessary.

    pyfaidx (via Biopython's bgzf reader) cannot reliably seek within these BGZF
    assemblies -- random access past the first block raises "A BGZF block should
    start with ...". Plain FASTA + .fai works, so bgzipped inputs are expanded
    once into PLAIN_ROOT and cached there.
    """
    if path.suffix != ".gz":
        return path
    PLAIN_ROOT.mkdir(parents=True, exist_ok=True)
    plain = PLAIN_ROOT / (path.name[: -len(".gz")] if path.name.endswith(".fna.gz")
                          else path.name[: -len(".gz")])
    if plain.exists() and Path(str(plain) + ".fai").exists():
        return plain
    tmp = Path(str(plain) + ".part")
    with gzip.open(path, "rb") as src, open(tmp, "wb") as out:
        shutil.copyfileobj(src, out, length=1 << 22)
    tmp.rename(plain)
    subprocess.run(["samtools", "faidx", str(plain)], check=True)
    return plain


def fetch_assembly(acc: str) -> Path:
    """Locate an indexed, plain FASTA for `acc`, fetching from NCBI if needed.

    Prefers a locally available copy (Shuo's alt-haplotype directory, then our
    cache); bgzipped sources are expanded to plain FASTA for random access.
    """
    hit = resolve_local(acc)
    if hit is None:
        from vgp500_variant_fetch import ensure_one
        acc2, status = ensure_one(acc)
        hit = resolve_local(acc2)
        if hit is None:
            raise RuntimeError(f"could not obtain an indexed assembly for {acc} (status={status})")
    return ensure_plain(hit)


def asm_from_paf(paf_gz: Path) -> str:
    """Read the query assembly accession out of the first PAF record.

    Direction keys are not uniform across the run: newer pairs use
    `a_as_query`/`b_as_query`, older ones `pri_as_query`/`alt_as_query`. Rather
    than guess which accession is 'a' or 'pri', read it off the PAF itself --
    sequence names carry the form `<ASSEMBLY>#<hap_idx>#<CONTIG>`.
    """
    with gzip.open(paf_gz, "rt") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            m = re.match(r"(GC[AF]_\d+\.\d+)", line.split("\t", 1)[0])
            if m:
                return m.group(1)
            break
    raise RuntimeError(f"cannot read assembly accession from {paf_gz}")


def run_pair(row: dict) -> list[dict]:
    pair_id, asm_a, asm_b = row["pair_id"], row["asm_a"], row["asm_b"]
    pdir = PAIR_ROOT / pair_id
    expected = json.loads((pdir / ".complete.json").read_text())

    out = []
    for direction, exp in expected["per_direction"].items():
        paf_gz = pdir / f"{pair_id}.{direction}.1to1.paf.gz"
        if not paf_gz.exists():
            continue
        qacc = asm_from_paf(paf_gz)
        if qacc not in (asm_a, asm_b):
            raise RuntimeError(f"{pair_id}: PAF query {qacc} matches neither {asm_a} nor {asm_b}")
        tacc = asm_b if qacc == asm_a else asm_a
        plain = Path("/tmp") / f"{pair_id}.{direction}.paf"
        with gzip.open(paf_gz, "rb") as src, open(plain, "wb") as dst:
            shutil.copyfileobj(src, dst, length=1 << 22)
        res = classify_direction(str(plain), str(fetch_assembly(qacc)), str(fetch_assembly(tacc)))
        plain.unlink(missing_ok=True)

        ok = (res["mismatches"] == exp["mismatches"]
              and res["matches"] == exp["matches"]
              and res["target_cols"] == exp["target_cols"])
        rec = {
            "pair_id": pair_id, "species": row["species"], "direction": direction,
            "asm_query": qacc, "asm_target": tacc,
            "mismatches": res["mismatches"], "matches": res["matches"],
            "target_cols": res["target_cols"], "pi_snv": round(res["pi_snv"], 8),
            "gc_changing": res["gc_changing"], "gc_conserving": res["gc_conserving"],
            "classified": res["classified"], "unclassified": res["unclassified"],
            "cpg_mismatches": res["cpg_mismatches"],
            "f_gc_changing": round(res["f_gc_changing"], 6),
            "pi_gc_changing": round(res["pi_gc_changing"], 9),
            "pi_gc_conserving": round(res["pi_gc_conserving"], 9),
            "masked_runs": res["masked_runs"], "validated": "yes" if ok else "NO",
        }
        for k in ("AC", "AG", "AT", "CG", "CT", "GT"):
            rec[f"n_{k}"] = res["class_counts"].get(k, 0)
        out.append(rec)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args(argv)

    with open(args.pairs) as fh:
        pairs = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("pair_id")]
    done = set()
    out_path = Path(args.out)
    if out_path.exists():
        with open(out_path) as fh:
            done = {r["pair_id"] for r in csv.DictReader(fh, delimiter="\t")}
        print(f"resuming: {len(done)} pairs already present", flush=True)
    todo = [p for p in pairs if p["pair_id"] not in done]
    print(f"{len(todo)} pairs to run", flush=True)

    new_file = not out_path.exists()
    with open(out_path, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t")
        if new_file:
            w.writeheader()
        if args.workers <= 1:
            for i, p in enumerate(todo, 1):
                rows = run_pair(p)
                for r in rows:
                    w.writerow(r)
                fh.flush()
                v = " ".join(f"{r['direction']}={r['validated']}" for r in rows)
                print(f"[{i}/{len(todo)}] {p['species']}: {v}", flush=True)
        else:
            with ProcessPoolExecutor(max_workers=args.workers) as ex:
                futs = {ex.submit(run_pair, p): p for p in todo}
                errors = []
                for i, fut in enumerate(as_completed(futs), 1):
                    p = futs[fut]
                    try:
                        rows = fut.result()
                    except Exception as exc:  # noqa: BLE001
                        errors.append(f"{p['pair_id']}: {exc}")
                        print(f"[{i}/{len(todo)}] FAIL {p['pair_id']}: {exc}", flush=True)
                        continue
                    for r in rows:
                        w.writerow(r)
                    fh.flush()
                    print(f"[{i}/{len(todo)}] {p['species']} ({len(rows)} dirs)", flush=True)
                print(f"errors: {len(errors)}", flush=True)
                for e in errors[:20]:
                    print("  ", e, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

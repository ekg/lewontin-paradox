#!/usr/bin/env python3
"""Ensure every assembly needed by the VGP-500 pairs is available and indexed.

Sources, in order of preference:
  1. a local directory of ready bgzipped assemblies (Shuo's alt-haplotype copy),
     named `<ACC>.fna.gz` with `<ACC>.fna.gz.fai` / `.gzi` alongside
  2. a local cache of plain `<ACC>.genomic.fna` (already-fetched, faidx'd)
  3. NCBI FTP, downloaded as `.fna.gz` and kept **compressed** (bgzf + .fai/.gzi),
     so a full run costs ~0.5 GB per genome instead of ~2.5 GB

The assemblies must be the accessioned ones: the pri/alt PAFs name sequences
`<ASSEMBLY>#<hap_idx>#<CONTIG>`. Shuo's files use exactly that convention. NCBI's
raw FASTAs use bare contig accessions, which the classifier resolves as a
fallback.

Usage
  vgp500_variant_fetch.py --pairs pairs.tsv [--workers 8]
Prints a summary and exits non-zero listing anything that could not be resolved.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import re
import shutil
import subprocess
import sys
import urllib.request
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

QUIET_DIR = Path("/mnt/nvme2n1/shuoc/alt_genomes_copy")   # Shuo's alt haplotypes
CACHE_DIR = Path("/moosefs/erikg/vgp/pri_alt/asm_ncbi")    # ours
DEFAULT_PAIRS = "/moosefs/erikg/vgp/pri_alt/results/pi_per_pair_qc.tsv"


def candidates(acc: str) -> list[Path]:
    return [
        QUIET_DIR / f"{acc}.fna.gz",
        CACHE_DIR / f"{acc}.fna.gz",
        CACHE_DIR / f"{acc}.genomic.fna.gz",
        CACHE_DIR / f"{acc}.genomic.fna",
    ]


def indexed(path: Path) -> bool:
    if path.suffix == ".gz":
        return Path(str(path) + ".fai").exists()
    return Path(str(path) + ".fai").exists()


def resolve_local(acc: str) -> Path | None:
    for p in candidates(acc):
        if p.exists() and indexed(p):
            return p
    return None


def ncbi_dir(acc: str) -> str:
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


def ensure_one(acc: str) -> tuple[str, str]:
    """Return (acc, status) where status is 'local', 'cached', 'fetched' or an error."""
    hit = resolve_local(acc)
    if hit:
        return acc, "local" if hit.parent == QUIET_DIR else "cached"

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    dest = CACHE_DIR / f"{acc}.fna.gz"
    if not dest.exists():
        d = ncbi_dir(acc)
        url = f"{d}{d.rstrip('/').rsplit('/', 1)[-1]}_genomic.fna.gz"
        tmp = CACHE_DIR / f"{acc}.fna.gz.part"
        # -f makes curl fail on HTTP errors; without it a 404 body is saved as
        # if it were the genome (seen in practice as an HTML error page).
        subprocess.run(["curl", "-fsSL", "--retry", "3", "-o", str(tmp), url], check=True)
        with open(tmp, "rb") as fh:
            if fh.read(2) != b"\x1f\x8b":
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"{acc}: downloaded body is not gzip ({url})")
        tmp.rename(dest)
    if not Path(str(dest) + ".fai").exists():
        # NCBI ships bgzf, so faidx works in place.
        r = subprocess.run(["samtools", "faidx", str(dest)], capture_output=True, text=True)
        if r.returncode != 0:
            # Not bgzf: decompress, re-bgzip, and index the recompressed file.
            # NOTE bgzip appends .gz to the input name, so track that path.
            plain = CACHE_DIR / f"{acc}.genomic.fna"
            with gzip.open(dest, "rb") as src, open(plain, "wb") as out:
                shutil.copyfileobj(src, out, length=1 << 22)
            dest.unlink(missing_ok=True)
            subprocess.run(["bgzip", "-@", "2", "-f", str(plain)], check=True)
            recompressed = Path(str(plain) + ".gz")   # <acc>.genomic.fna.gz
            plain.unlink(missing_ok=True)
            subprocess.run(["samtools", "faidx", str(recompressed)], check=True)
    return acc, "fetched"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", default=DEFAULT_PAIRS)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args(argv)

    need: set[str] = set()
    with open(args.pairs) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pid = r.get("pair_id") or ""
            if "__" in pid:
                a, b = pid.split("__")
                need.add(a); need.add(b)
    print(f"{len(need)} unique assemblies needed", flush=True)

    have = sum(1 for a in need if resolve_local(a))
    print(f"already available: {have}; to fetch: {len(need) - have}", flush=True)

    errors = []
    counts = {"local": 0, "cached": 0, "fetched": 0}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(ensure_one, a): a for a in sorted(need)}
        for i, fut in enumerate(as_completed(futs), 1):
            acc = futs[fut]
            try:
                _, status = fut.result()
                counts[status] = counts.get(status, 0) + 1
            except Exception as exc:  # noqa: BLE001
                errors.append(f"{acc}: {exc}")
                print(f"  FAIL {acc}: {exc}", flush=True)
            if i % 25 == 0 or i == len(futs):
                print(f"[{i}/{len(futs)}] {counts} errors={len(errors)}", flush=True)

    print(f"\nsummary: {counts}, errors={len(errors)}", flush=True)
    if errors:
        print("\n".join(errors[:40]))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""VGP-500 site-class-resolved heterozygosity from pri/alt base comparison.

Purpose
-------
`vgp500_pi.py` estimates pi from the PAF's `cg:Z` CIGAR counts and never touches
a sequence, so it cannot say *what kind* of difference each mismatch is. This
script walks the same enforced 1:1 alignments and actually compares bases,
classifying every counted mismatch into GC-class-changing vs GC-class-conserving
substitutions.

Why the classes matter
----------------------
gBGC acts only on heterozygotes whose two alleles differ in GC class (one in
{A,T}, the other in {G,C}). Sites whose alleles are both weak (A/T) or both
strong (G/C) are structurally immune to the conversion bias. Linked selection,
by contrast, is blind to GC class and compresses both equally. So

  * gBGC          -> GC-conserving diversity keeps climbing with Nc while
                     GC-changing diversity saturates: the substitution spectrum
                     of *heterozygotes* shifts away from GC-changing classes as
                     population size grows.
  * linked select -> both classes compressed identically; spectrum unchanged.

Classes (unordered base pairs, 6 possibilities):
  GC-changing  : AG, TC (transitions), AC, TG (transversions)
  GC-conserving: AT, CG (transversions that preserve weak/strong status)

CpG context is counted separately, because C->T at a methylated CpG is the
dominant mutation in many vertebrates (hypermutable) and would otherwise
masquerade as evidence.

Comparability
-------------
The `mism` accumulation replicates `vgp500_pi.pi_from_paf` exactly, including
its masked-X handling: a run of >= mask_x_run consecutive X tokens suppresses
the token that crosses the threshold and everything after it, while tokens
already accumulated in the open run remain in the count. Classified totals
therefore sum to the `mismatches` field of the corresponding `.complete.json`,
which is the validation check.

Usage
-----
  vgp500_variant_classes.py --paf A.b_as_query.1to1.paf --query q.fa --target t.fa
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter

from pyfaidx import Fasta

CG_TOKEN = re.compile(r"(\d+)([=XIDNSHP])")

WEAK = {"A", "T"}
STRONG = {"G", "C"}

# unordered pair -> class label
def classify_pair(a: str, b: str) -> str:
    """Return the unordered-class label of a mismatch."""
    if a == b:
        return "same"
    key = "".join(sorted((a.upper(), b.upper())))
    return key  # 'AG', 'AC', 'AT', 'CG', 'CT'->'CT', 'GT'

GC_CHANGING = {"AG", "CT", "AC", "GT"}
GC_CONSERVING = {"AT", "CG"}

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def parse_paf(path: str):
    """Yield (qname, qlen, qstart, qend, strand, tname, tlen, tstart, tend, cigar)."""
    with open(path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            cigar = None
            for tag in f[12:]:
                if tag.startswith("cg:Z:"):
                    cigar = tag[5:]
                    break
            if cigar is None:
                continue
            yield (
                f[0], int(f[1]), int(f[2]), int(f[3]), f[4],
                f[5], int(f[6]), int(f[7]), int(f[8]), cigar,
            )


def resolve(fa, name: str) -> str:
    """Map a PAF sequence name onto the FASTA.

    The pri/alt alignments were built from NCBI-distributed assemblies, so PAF
    names carry the form `<ASSEMBLY>#<hap_idx>#<CONTIG>` while the FASTA
    headers are the bare contig accessions. Try the name verbatim first (in
    case a FASTA really is named that way), then the segment after the last
    '#'.
    """
    if name in fa:
        return name
    if "#" in name:
        bare = name.rsplit("#", 1)[-1]
        if bare in fa:
            return bare
    raise KeyError(f"{name!r} not in {fa.filename} (tried bare {name.rsplit('#', 1)[-1]!r})")


def classify_direction(paf_path: str, query_fa: str, target_fa: str,
                       mask_x_run: int = 20) -> dict:
    qfa = Fasta(query_fa, as_raw=True, sequence_always_upper=True)
    tfa = Fasta(target_fa, as_raw=True, sequence_always_upper=True)

    counts = Counter()
    matches = mism = ins = dele = 0
    masked_cols = masked_runs = 0
    cpg_mism = 0
    class_counts: Counter = Counter()
    class_cpg: Counter = Counter()
    # per-class denominators are the same (all target columns); recorded once
    n_records = 0

    for (qname, qlen, qstart, qend, strand, tname, tlen, tstart, tend, cigar) in parse_paf(paf_path):
        n_records += 1
        qname = resolve(qfa, qname)
        tname = resolve(tfa, tname)
        qseq = str(qfa[qname][qstart:qend])
        if strand == "-":
            qseq = revcomp(qseq)
        # CpG context needs one base either side of the target interval
        t_lo = max(0, tstart - 1)
        t_hi = min(tlen, tend + 1)
        tseq_ext = str(tfa[tname][t_lo:t_hi])
        tseq = tseq_ext[tstart - t_lo: tend - t_lo]

        qi = 0
        ti = 0
        run_x = 0
        for count_s, op in CG_TOKEN.findall(cigar):
            count = int(count_s)
            if op == "X":
                if mask_x_run and run_x + count >= mask_x_run:
                    masked_cols += count + (run_x if run_x and run_x < mask_x_run else 0)
                    masked_runs += 1
                    run_x = -count
                    qi += count
                    ti += count
                    continue
                run_x = 0 if run_x < 0 else run_x + count
                # classify these mismatches
                for k in range(count):
                    a = tseq[ti + k]           # target (= reference) base
                    b = qseq[qi + k]           # query (= alternate haplotype) base
                    lab = classify_pair(a, b)
                    if lab == "same":
                        # CIGAR claimed X but bases agree; can happen at
                        # degeneracy edges. Do not invent a class.
                        continue
                    class_counts[lab] += 1
                    # CpG: reference C followed by G, or reference G preceded by C
                    left = tseq_ext[ti + k - 1 + (tstart - t_lo)] if (ti + k - 1 + (tstart - t_lo)) >= 0 else ""
                    right = tseq_ext[ti + k + 1 + (tstart - t_lo)] if (ti + k + 1 + (tstart - t_lo)) < len(tseq_ext) else ""
                    is_cpg = (a == "C" and right == "G") or (a == "G" and left == "C")
                    if is_cpg:
                        cpg_mism += 1
                        class_cpg[lab] += 1
                mism += count
                qi += count
                ti += count
            else:
                run_x = 0
                if op == "=":
                    matches += count
                    qi += count
                    ti += count
                elif op == "I":
                    ins += count
                    qi += count
                elif op == "D":
                    dele += count
                    ti += count
                # N/S/H/P: not expected in cg cigar; ignore for counting

    target_cols = matches + mism + dele
    gc_changing = sum(v for k, v in class_counts.items() if k in GC_CHANGING)
    gc_conserving = sum(v for k, v in class_counts.items() if k in GC_CONSERVING)
    classified = gc_changing + gc_conserving
    return {
        "paf": paf_path,
        "records": n_records,
        "matches": matches,
        "mismatches": mism,
        "insertions": ins,
        "deletions": dele,
        "masked_columns": masked_cols,
        "masked_runs": masked_runs,
        "target_cols": target_cols,
        "pi_snv": (mism / target_cols) if target_cols else None,
        "class_counts": dict(sorted(class_counts.items())),
        "class_cpg": dict(sorted(class_cpg.items())),
        "gc_changing": gc_changing,
        "gc_conserving": gc_conserving,
        "classified": classified,
        "unclassified": mism - classified,
        "cpg_mismatches": cpg_mism,
        # the discriminating statistics
        "f_gc_changing": (gc_changing / classified) if classified else None,
        "pi_gc_changing": (gc_changing / target_cols) if target_cols else None,
        "pi_gc_conserving": (gc_conserving / target_cols) if target_cols else None,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--paf", required=True, help="enforced 1:1 PAF for one direction")
    ap.add_argument("--query", required=True, help="query assembly FASTA (indexed)")
    ap.add_argument("--target", required=True, help="target assembly FASTA (indexed)")
    ap.add_argument("--mask-x-run", type=int, default=20)
    ap.add_argument("--out", default=None, help="write JSON here")
    args = ap.parse_args(argv)

    res = classify_direction(args.paf, args.query, args.target, args.mask_x_run)
    blob = json.dumps(res, indent=2, sort_keys=True)
    if args.out:
        with open(args.out, "w") as fh:
            fh.write(blob + "\n")
    else:
        print(blob)
    return 0


if __name__ == "__main__":
    sys.exit(main())

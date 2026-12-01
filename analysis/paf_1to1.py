#!/usr/bin/env python3
"""CLI wrapper around the repo's exact-1:1 PAF enforcement.

Reuses `enforce_exact_paf_multiplicity` verbatim from analysis/vgp_10_pilot.py --
the same function that produced the validated pri/alt 1:1 sets -- so cross-species
spectra are filtered by an identical policy and remain comparable.

  paf_1to1.py IN.paf[.gz] OUT.paf

Prints the returned stats as TSV on stdout.
"""
import gzip
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vgp_10_pilot import enforce_exact_paf_multiplicity  # noqa: E402


def main(argv):
    if len(argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    src, dst = Path(argv[1]), Path(argv[2])
    tmp = None
    if src.suffix == ".gz":
        fd, name = tempfile.mkstemp(suffix=".paf")
        tmp = Path(name)
        with gzip.open(src, "rb") as fh, open(fd, "wb") as out:
            shutil.copyfileobj(fh, out, length=1 << 22)
        src = tmp
    try:
        stats = enforce_exact_paf_multiplicity(str(src), str(dst))
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)
    for k in ("native_records", "retained_records",
              "exact_maximum_query_overlap_depth", "exact_maximum_target_overlap_depth"):
        if k in stats:
            print(f"{k}\t{stats[k]}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

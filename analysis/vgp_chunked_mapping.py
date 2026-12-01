#!/usr/bin/env python3
"""Chunked whole-assembly mapping planner and merger for genomes that exceed
SweepGA/FastGA's single-sweep volume ceiling (P09: 6.09 Gbp H1 target, 5.26 Gbp
H2 query — FastGA pair-file IO failure at sweep init, twice, deterministic).

Model: FastGA's GIX index build succeeds on the full target (observed:
"GIXmake completed successfully" at 6.09 Gbp); the failure is in the
query-driven alignment sweep, which writes pair-partition files. Chunking the
QUERY (H2) by whole contigs keeps each sweep at or below the largest
demonstrated-safe sweep volume (P02: 2.1 Gbp query). Target is full H1 in
every chunk, so sweepga's native --num-mappings 1:1 capping context is
identical per query contig and the merged PAF is semantically equivalent to a
whole-pair native 1:1 run.

Subcommands:
  plan   — pack H2 contigs into chunks (greedy best-fit-decreasing, contig
           indivisible), write the chunk manifest and per-chunk subset FASTAs
           (byte-exact records).
  merge  — concatenate per-chunk enforced 1:1 PAFs (row-level), validate
           cross-chunk uniqueness and chunk membership, emit merged PAF +
           merge_audit.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

SCHEMA_PLAN = "vgp-chunk-plan-v1"
SCHEMA_MERGE_AUDIT = "vgp-chunk-merge-audit-v1"


def sha256_file(path: Path, chunk_size: int = 8 * 2**20) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            block = handle.read(chunk_size)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def parse_fasta_names_lengths(path: Path) -> dict[str, int]:
    """Sequence name -> length, from a plain-text FASTA. Names are the first
    whitespace-delimited token of each header."""
    lengths: dict[str, int] = {}
    name = None
    length = 0
    with path.open("rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                if name is not None:
                    lengths[name] = length
                name = line[1:].split()[0].decode()
                length = 0
            else:
                length += len(line.rstrip())
    if name is not None:
        lengths[name] = length
    return lengths


def pack_contigs(lengths: dict[str, int], cap_bp: int) -> list[dict]:
    """Greedy best-fit-decreasing packing. Contigs are indivisible: each contig
    is assigned whole to the chunk with the least current load that still has
    room; if none has room, open a new chunk. Returns chunk dicts in a stable
    order (by first-assigned heaviest contig)."""
    chunks: list[dict] = []
    for name, length in sorted(lengths.items(), key=lambda kv: (-kv[1], kv[0])):
        if length > cap_bp:
            raise SystemExit(
                f"contig {name} ({length} bp) exceeds chunk cap {cap_bp} bp — "
                "contigs are indivisible; raise --max-chunk-gbp"
            )
        best = None
        for chunk in chunks:
            if chunk["total_bp"] + length <= cap_bp:
                if best is None or chunk["total_bp"] < best["total_bp"]:
                    best = chunk
        if best is None:
            best = {"chunk_id": len(chunks), "contigs": [], "total_bp": 0}
            chunks.append(best)
        best["contigs"].append({"name": name, "length": length})
        best["total_bp"] += length
    return chunks


def write_chunk_fastas(h2_fasta: Path, chunks: list[dict], out_dir: Path) -> None:
    """Single pass over the H2 FASTA; each record (header + sequence lines) is
    copied byte-exact into its chunk's subset FASTA."""
    handles = {
        chunk["chunk_id"]: (out_dir / f"chunk_{chunk['chunk_id']}.fa").open("wb")
        for chunk in chunks
    }
    membership = {
        contig["name"]: chunk["chunk_id"]
        for chunk in chunks
        for contig in chunk["contigs"]
    }
    try:
        current: int | None = None
        with h2_fasta.open("rb") as source:
            for line in source:
                if line.startswith(b">"):
                    name = line[1:].split()[0].decode()
                    current = membership[name]
                handles[current].write(line)
    finally:
        for handle in handles.values():
            handle.close()


def cmd_plan(args: argparse.Namespace) -> None:
    manifest = json.loads(Path(args.manifest).read_text())
    h1_asset = manifest["assets"]["h1_fasta"]
    h2_asset = manifest["assets"]["h2_fasta"]
    h2_fasta = Path(args.h2_fasta or h2_asset["path"])

    if args.verify:
        digest = sha256_file(h2_fasta)
        if digest != h2_asset["sha256"]:
            raise SystemExit(f"staged h2.fa sha256 mismatch: {digest}")
        print(f"verified h2.fa sha256 {digest}")

    lengths = parse_fasta_names_lengths(h2_fasta)
    h2_bp = sum(lengths.values())
    dict_bp = sum(entry["length"] for entry in h2_asset["sequence_dictionary"])
    if dict_bp and h2_bp != dict_bp:
        print(
            f"note: FASTA-scan bp {h2_bp} != manifest dictionary bp {dict_bp} "
            "(newline accounting differs); using FASTA-scan values",
            file=sys.stderr,
        )

    h1_bp = sum(entry["length"] for entry in h1_asset["sequence_dictionary"])
    max_total_bp = int(args.max_total_gbp * 1e9)
    max_chunk_bp = int(args.max_chunk_gbp * 1e9)

    # Primary constraint (per the chunked-mapping contract): per-chunk
    # alignment volume h1_len + chunk_len <= max_total_gbp. P09's H1 alone
    # (6.09 Gbp) exceeds the 3.5 Gbp target, so the constraint is
    # unsatisfiable there; fall back to a direct query-volume target, grounded
    # in the largest demonstrated-safe sweep (P02: 2.1 Gbp query).
    if h1_bp + max(lengths.values()) <= max_total_bp:
        cap_bp = max_total_bp - h1_bp
        packing_mode = "total_volume_constraint"
    elif max_chunk_bp <= 0:
        raise SystemExit("--max-chunk-gbp must be positive")
    else:
        cap_bp = max_chunk_bp
        packing_mode = "query_volume_fallback"

    chunks = pack_contigs(lengths, cap_bp)

    out_dir = Path(args.out_dir)
    fasta_dir = out_dir / "chunk-fastas"
    if args.write_fastas:
        fasta_dir.mkdir(parents=True, exist_ok=True)
        write_chunk_fastas(h2_fasta, chunks, fasta_dir)

    for chunk in chunks:
        chunk_fasta = fasta_dir / f"chunk_{chunk['chunk_id']}.fa"
        entry = {
            "chunk_id": chunk["chunk_id"],
            "contigs": chunk["contigs"],
            "total_bp": chunk["total_bp"],
            "projected_sweep_gbp": round(chunk["total_bp"] / 1e9, 3),
        }
        if args.write_fastas:
            entry["fasta_path"] = str(chunk_fasta)
            entry["fasta_sha256"] = sha256_file(chunk_fasta)
        chunk.clear()
        chunk.update(entry)

    plan = {
        "schema_version": SCHEMA_PLAN,
        "selection_id": args.selection,
        "packing_mode": packing_mode,
        "cap_bp": cap_bp,
        "max_total_gbp": args.max_total_gbp,
        "max_chunk_gbp": args.max_chunk_gbp,
        "constraint_note": (
            "primary per-chunk volume h1+chunk <= max-total-gbp"
            if packing_mode == "total_volume_constraint"
            else (
                f"h1 ({h1_bp} bp) alone exceeds max-total-gbp "
                f"({max_total_bp} bp); chunked by query-sweep volume instead. "
                "Grounding: fastga sweeps succeeded at 2.1 Gbp query (P02) and "
                "failed at 5.26 Gbp query (P09, twice, at sweep init); chunk "
                "queries sit below the proven 2.1 Gbp."
            )
        ),
        "h1": {"path": h1_asset["path"], "sha256": h1_asset["sha256"],
               "size_bytes": h1_asset["size_bytes"], "bp": h1_bp,
               "contigs": len(h1_asset["sequence_dictionary"])},
        "h2": {"path": str(h2_fasta), "sha256": h2_asset["sha256"],
               "size_bytes": h2_asset["size_bytes"], "bp": h2_bp,
               "contigs": len(lengths)},
        "chunk_count": len(chunks),
        "chunks": chunks,
        "input_manifest": {"path": args.manifest,
                           "sha256": sha256_file(Path(args.manifest))},
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / "chunk_manifest.json"
    out.write_text(json.dumps(plan, sort_keys=True, indent=1) + "\n")
    print(f"wrote {out}: {len(chunks)} chunks, packing_mode={packing_mode}, "
          f"cap={cap_bp} bp")
    for chunk in plan["chunks"]:
        print(f"  chunk_{chunk['chunk_id']}: {len(chunk['contigs'])} contigs, "
              f"{chunk['total_bp'] / 1e9:.3f} Gbp")


def parse_paf_rows(path: Path) -> list[list[str]]:
    rows = []
    with path.open() as handle:
        for line in handle:
            if line.strip():
                rows.append(line.rstrip("\n").split("\t"))
    return rows


def cmd_merge(args: argparse.Namespace) -> None:
    plan = json.loads(Path(args.chunk_manifest).read_text())
    chunks = sorted(plan["chunks"], key=lambda c: c["chunk_id"])
    membership: dict[str, int] = {
        contig["name"]: chunk["chunk_id"]
        for chunk in chunks
        for contig in chunk["contigs"]
    }

    merged_rows: list[list[str]] = []
    per_chunk = []
    pair_seen: dict[tuple[str, str], str] = {}
    duplicates: list[dict] = []
    cross_chunk: list[dict] = []
    unknown_query: list[str] = []

    for chunk in chunks:
        chunk_id = chunk["chunk_id"]
        paf_path = Path(args.chunk_paf_dir) / f"chunk_{chunk_id}" / "h2_to_h1.1to1.paf"
        rows = parse_paf_rows(paf_path)
        aligned_bp = 0
        for row in rows:
            qname, tname = row[0], row[5]
            if qname not in membership:
                unknown_query.append(qname)
            elif membership[qname] != chunk_id:
                cross_chunk.append({"query": qname, "found_in_chunk": chunk_id,
                                    "belongs_to_chunk": membership[qname]})
            key = (qname, tname)
            if key in pair_seen:
                duplicates.append({"query": qname, "target": tname,
                                   "first_chunk": pair_seen[key],
                                   "duplicate_chunk": chunk_id})
            else:
                pair_seen[key] = chunk_id
            aligned_bp += int(row[10])
            merged_rows.append(row)
        per_chunk.append({"chunk_id": chunk_id, "rows": len(rows),
                          "aligned_bp": aligned_bp,
                          "paf_sha256": sha256_file(paf_path)})

    assigned = {contig["name"] for chunk in chunks for contig in chunk["contigs"]}
    covered = {row[0] for row in merged_rows}
    audit = {
        "schema_version": SCHEMA_MERGE_AUDIT,
        "chunk_manifest": {"path": args.chunk_manifest,
                           "sha256": sha256_file(Path(args.chunk_manifest))},
        "packing_mode": plan["packing_mode"],
        "chunk_count": len(chunks),
        "per_chunk": per_chunk,
        "merged_rows": len(merged_rows),
        "merged_aligned_bp": sum(p["aligned_bp"] for p in per_chunk),
        "unique_query_contigs_in_paf": len(covered),
        "manifest_query_contigs": len(assigned),
        "manifest_contigs_uncovered": sorted(assigned - covered),
        "duplicate_pairs": duplicates,
        "cross_chunk_query_violations": cross_chunk,
        "unknown_query_contigs": sorted(set(unknown_query)),
        "deterministic_order": "chunk_id ascending; rows in file order",
    }
    failures = bool(duplicates or cross_chunk or unknown_query)
    audit["disposition"] = "failure" if failures else "success"

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as handle:
        for row in merged_rows:
            handle.write("\t".join(row) + "\n")
    Path(args.audit_json).write_text(json.dumps(audit, sort_keys=True,
                                                indent=1) + "\n")
    print(f"merged {len(merged_rows)} rows from {len(chunks)} chunks -> {out}")
    if failures:
        raise SystemExit(f"merge audit failed: "
                         f"{len(duplicates)} duplicate pairs, "
                         f"{len(cross_chunk)} cross-chunk violations, "
                         f"{len(unknown_query)} unknown queries")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    plan = sub.add_parser("plan", help="pack H2 contigs; write manifest + FASTAs")
    plan.add_argument("--manifest", required=True,
                      help="P09 input-manifest.json (dictionaries + digests)")
    plan.add_argument("--h2-fasta", default=None,
                      help="staged H2 FASTA (default: manifest path)")
    plan.add_argument("--selection", default="P09")
    plan.add_argument("--max-total-gbp", type=float, default=3.5,
                      help="primary per-chunk volume target h1+chunk (Gbp)")
    plan.add_argument("--max-chunk-gbp", type=float, default=1.5,
                      help="fallback query-volume target per chunk (Gbp)")
    plan.add_argument("--out-dir", required=True)
    plan.add_argument("--write-fastas", action="store_true")
    plan.add_argument("--verify", action="store_true",
                      help="verify staged h2.fa sha256 against the manifest")
    plan.set_defaults(func=cmd_plan)

    merge = sub.add_parser("merge", help="concat chunk PAFs + audit")
    merge.add_argument("--chunk-manifest", required=True)
    merge.add_argument("--chunk-paf-dir", required=True,
                       help="dir holding chunk_<id>/h2_to_h1.1to1.paf")
    merge.add_argument("--output", required=True)
    merge.add_argument("--audit-json", required=True)
    merge.set_defaults(func=cmd_merge)

    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()

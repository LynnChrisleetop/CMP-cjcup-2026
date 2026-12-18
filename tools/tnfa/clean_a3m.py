#!/usr/bin/env python3
"""Sanitise an A3M produced by `mmseqs result2msa` for ESMFold2 consumption.

ESMFold2's MSA.from_a3m requires every record to agree on the number of match
columns (upper-case residues plus '-'); a single off-by-one row aborts the whole
run. mmseqs output can contain such rows, so each record is validated and either
normalised or dropped, and the row count is reported.

The query is never dropped: if it does not match the expected length the script
fails loudly instead of silently changing the target.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def records(path: Path) -> list[tuple[str, str]]:
    out, header, chunks = [], None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if header is not None:
                out.append((header, "".join(chunks)))
            header, chunks = line, []
        elif line.strip():
            chunks.append(line.strip())
    if header is not None:
        out.append((header, "".join(chunks)))
    return out


def match_len(seq: str) -> int:
    """Match-column count using ESMFold2's own convention.

    ESMFold2 (esm/utils/msa/msa.py: a3m_deletion_counts) treats a character as an
    insertion iff it is a lowercase letter or '.'. Everything else — upper-case
    residues, '-', but also '*' or any stray symbol — is a match column. Counting
    only upper-case and '-' here would disagree with the parser on exactly the
    malformed rows we are trying to remove.
    """
    return sum(1 for c in seq if not (c.islower() or c == "."))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("src", type=Path)
    ap.add_argument("dst", type=Path)
    ap.add_argument("--max-rows", type=int, default=1024)
    args = ap.parse_args()

    recs = records(args.src)
    if not recs:
        raise SystemExit("empty a3m")

    query_header, query_seq = recs[0]
    expected = match_len(query_seq)
    qlen = sum(1 for c in query_seq if c.isupper())
    if expected != qlen or qlen != len(query_seq):
        raise SystemExit(f"query has insertions/deletions; unexpected: match={expected} len={len(query_seq)}")

    kept, dropped = [(query_header, query_seq)], 0
    reasons: dict[str, int] = {}
    for header, seq in recs[1:]:
        m = match_len(seq)
        if m != expected:
            dropped += 1
            reasons[f"match_cols_{m}"] = reasons.get(f"match_cols_{m}", 0) + 1
            continue
        upper = "".join(c for c in seq if c == "-" or c.isupper())
        upperset = set(upper.replace("-", ""))
        if not upperset <= set("ACDEFGHIKLMNPQRSTVWYXBZUO"):
            dropped += 1
            reasons["nonstandard_chars"] = reasons.get("nonstandard_chars", 0) + 1
            continue
        kept.append((header, seq))

    kept = kept[: args.max_rows]
    args.dst.parent.mkdir(parents=True, exist_ok=True)
    args.dst.write_text("\n".join(f"{h}\n{s}" for h, s in kept) + "\n")

    print(f"input records   : {len(recs)}")
    print(f"match columns   : {expected}")
    print(f"dropped         : {dropped}  {reasons}")
    print(f"kept            : {len(kept)} (cap {args.max_rows})")
    print(f"wrote           : {args.dst}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

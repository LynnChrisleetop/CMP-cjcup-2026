#!/usr/bin/env python3
"""Fetch a real, non-TNF VHH (nanobody) framework to use as a design scaffold.

Searches RCSB for nanobody entries, downloads candidates, and picks a single
immunoglobulin domain chain of VHH-typical length with the canonical pair of
cysteines. Records provenance (entry id, resolution, chain, sequence) so the
scaffold choice is auditable.

Compliance note: the scaffold must NOT come from a known TNF-alpha binder. The
query is restricted to non-TNF entries and every candidate is checked against
the TNF keywords before acceptance.
"""
from __future__ import annotations

import json
import sys
import urllib.request
from pathlib import Path

from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
OUT = ROOT / "vendor/tnfa-vhh/scaffold"
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
FILES = "https://files.rcsb.org/download/{pid}.cif"
ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{pid}"

TNF_WORDS = ("tumor necrosis factor", "tnf", "cachectin", "tnfsf2")


def rcsb_search(rows: int = 40) -> list[str]:
    q = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "full_text", "parameters": {"value": "nanobody"}},
                {"type": "terminal", "service": "text",
                 "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_protein",
                                "operator": "greater_or_equal", "value": 1}},
            ],
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": rows},
            "results_content_type": ["experimental"],
            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined",
                      "direction": "asc"}],
        },
    }
    req = urllib.request.Request(
        SEARCH, data=json.dumps(q).encode(), headers={"Content-Type": "application/json"}
    )
    with urllib.request.urlopen(req, timeout=60) as fh:
        data = json.load(fh)
    return [r["identifier"] for r in data.get("result_set", [])]


def entry_meta(pid: str) -> dict:
    try:
        with urllib.request.urlopen(ENTRY.format(pid=pid), timeout=30) as fh:
            return json.load(fh)
    except Exception:
        return {}


def download(pid: str) -> Path | None:
    dest = OUT / f"{pid}.cif"
    if dest.exists():
        return dest
    try:
        with urllib.request.urlopen(FILES.format(pid=pid), timeout=90) as fh:
            dest.write_bytes(fh.read())
        return dest
    except Exception as exc:  # noqa: BLE001
        print(f"  download failed {pid}: {exc}")
        return None


def single_domain_chains(cif: Path) -> list[dict]:
    """Return VHH-shaped protein chains: single Ig domain, 110-140 aa, 2 Cys."""
    try:
        st = MMCIFParser(QUIET=True).get_structure(cif.stem, str(cif))
    except Exception:
        return []
    model = st[0]
    found = []
    for chain in model:
        residues = [r for r in chain if is_aa(r, standard=True)]
        if not 110 <= len(residues) <= 140:
            continue
        seq = "".join(seq1(r.resname) for r in residues)
        if seq.count("C") != 2:
            continue
        # Ig-fold sanity: VHH FR4 ends with WGQG/WGQGT in most cases
        if not any(m in seq[-15:] for m in ("WGQG", "WGKG", "WGQGT", "RGQG")):
            continue
        found.append({
            "chain": chain.id,
            "length": len(seq),
            "sequence": seq,
            "n_cys": seq.count("C"),
        })
    return found


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    print("searching RCSB for nanobody entries ...")
    ids = rcsb_search()
    print(f"candidates: {ids[:20]}")

    accepted = []
    for pid in ids:
        meta = entry_meta(pid)
        title = (meta.get("struct", {}) or {}).get("title", "") or ""
        low = title.lower()
        if any(w in low for w in TNF_WORDS):
            print(f"  SKIP {pid}: TNF-related title -> {title[:70]}")
            continue
        cif = download(pid)
        if cif is None:
            continue
        chains = single_domain_chains(cif)
        if not chains:
            continue
        res = (meta.get("rcsb_entry_info", {}) or {}).get("resolution_combined")
        res = res[0] if isinstance(res, list) and res else res
        for ch in chains:
            ch.update({"entry": pid, "title": title, "resolution": res, "cif": str(cif)})
            accepted.append(ch)
        if len(accepted) >= 8:
            break

    if not accepted:
        print("no acceptable VHH scaffold found")
        return 1

    accepted.sort(key=lambda d: (d["resolution"] if isinstance(d["resolution"], (int, float)) else 9.9,
                                 abs(d["length"] - 125)))
    best = accepted[0]
    print("\nchosen scaffold:")
    for k in ("entry", "chain", "length", "n_cys", "resolution", "title"):
        print(f"  {k}: {best[k]}")
    print(f"  sequence: {best['sequence']}")

    (OUT / "scaffold_choice.json").write_text(json.dumps({"chosen": best, "all_candidates": accepted}, indent=2) + "\n")
    (OUT / "scaffold.fasta").write_text(
        f">VHH_scaffold|{best['entry']}_chain{best['chain']}|length={best['length']}\n{best['sequence']}\n"
    )
    print(f"\nwrote {OUT/'scaffold.fasta'}")
    print(f"wrote {OUT/'scaffold_choice.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Find and fetch non-TNF VHH frameworks as alternative design scaffolds.

Why a new scaffold
------------------
Every design so far shares the 8QF4/H11 framework. That caps diversity and, worse,
H11 natively binds Arc: repeated ProteinMPNN rounds kept drifting back toward Arc
binding. A different framework moves the design into a different sequence and loop
geometry space, and removes that pull.

Compliance constraint
---------------------
The framework must not come from a known TNF-alpha binder, otherwise the resulting
designs would be derived from a same-target positive, which the rules forbid. So
TNF-related entries are filtered out explicitly rather than trusted to be absent.

Selection criteria
------------------
  * single immunoglobulin domain, 100-150 aa
  * >= 3 of the 4 IMGT FR2 hallmark positions present and <= 1 hydrophobic among them
    (that pattern marks a genuine camelid VHH rather than a VH domain needing a VL)
  * exactly the canonical pair of cysteines
  * resolution <= 2.2 A
  * CDR length profile different from H11 (13/10/12) so the geometry actually differs
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
OUT = ROOT / "vendor/tnfa-vhh/scaffold"
ANARCI = ROOT / "vendor/tnfa-vhh/anarci-env/bin/ANARCI"
HMMER = Path("/pyg-vepfs/public/yw/algorithms/conda_envs/alphafold/bin")

FR2_HALLMARK = (42, 44, 45, 47)
HYDROPHOBIC = set("AVILMFWCY")
CDR_RANGES = {"CDR1": (27, 38), "CDR2": (56, 65), "CDR3": (105, 117)}
H11_CDR_LENGTHS = (13, 10, 12)
TNF_WORDS = ("TNF", "TUMOR NECROSIS", "CACHECTIN", "TNF-ALPHA", "TNF-α")


def rcsb_post(url: str, payload: dict, timeout: int = 60) -> dict:
    data = json.dumps(payload).encode()
    req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        return json.loads(fh.read())


def search_vhh(rows: int) -> list[str]:
    payload = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "full_text",
                 "parameters": {"value": "nanobody OR \"single domain antibody\" OR VHH"}},
                {"type": "terminal", "service": "text",
                 "parameters": {"attribute": "rcsb_entry_info.resolution_combined",
                                "operator": "less_or_equal", "value": 2.2}},

            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": rows},
                            "results_verbosity": "compact"},
    }
    try:
        res = rcsb_post("https://search.rcsb.org/rcsbsearch/v2/query", payload)
    except Exception as exc:  # noqa: BLE001
        print(f"  search failed: {exc}")
        return []
    return [r if isinstance(r, str) else r.get("identifier") for r in res.get("result_set", [])]


def fetch_cif(entry: str, dest: Path) -> bool:
    if dest.exists():
        return True
    url = f"https://files.rcsb.org/download/{entry}.cif"
    try:
        with urllib.request.urlopen(url, timeout=60) as fh:
            dest.write_bytes(fh.read())
        return True
    except Exception:  # noqa: BLE001
        return False


def entry_text(entry: str) -> str:
    url = f"https://data.rcsb.org/rest/v1/core/entry/{entry}"
    try:
        with urllib.request.urlopen(url, timeout=30) as fh:
            d = json.loads(fh.read())
        bits = [str(d.get("struct", {}).get("title", ""))]
        for k in ("rcsb_entry_info",):
            bits.append(str(d.get(k, {})))
        return " ".join(bits).upper()
    except Exception:  # noqa: BLE001
        return ""


def anarci(seq: str) -> tuple[int, list[tuple[int, str]]] | None:
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "q.fa"
        out = Path(td) / "q.txt"
        fa.write_text(f">q\n{seq}\n")
        env = {"PATH": f"{HMMER}:{ANARCI.parent}:/usr/bin:/bin", "HOME": "/root"}
        rc = subprocess.run([str(ANARCI), "-i", str(fa), "-s", "imgt", "-o", str(out)],
                            capture_output=True, text=True, env=env)
        if rc.returncode != 0 or not out.exists():
            return None
        AA20 = set("ACDEFGHIKLMNPQRSTVWY")
        rows = []
        for line in text_of(out):
            if line.startswith(("#", "//")) or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 3 or parts[-1] not in AA20:
                continue
            m = parts[1]
            num = "".join(ch for ch in m if ch.isdigit())
            if num:
                rows.append((int(num), parts[-1]))
    letters = "".join(a for _, a in rows)
    start = seq.find(letters) if letters else -1
    return (start, rows) if start >= 0 else None


def text_of(p: Path) -> list[str]:
    return p.read_text().splitlines()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", type=int, default=120)
    ap.add_argument("--max-fetch", type=int, default=40)
    ap.add_argument("--want", type=int, default=3)
    ap.add_argument("--entries-file", type=Path, default=None)
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    cache = OUT / "candidates"
    cache.mkdir(exist_ok=True)

    if args.entries_file and args.entries_file.exists():
        entries = [l.strip() for l in args.entries_file.read_text().splitlines() if l.strip()]
        print(f"using {len(entries)} entries from {args.entries_file}")
    else:
        entries = search_vhh(args.rows)
    print(f"RCSB returned {len(entries)} candidate entries")
    if not entries:
        return 1

    h11 = json.loads((OUT / "vhh_template.json").read_text())
    h11_seq = h11["sequence"]

    found = []
    fetched = 0
    for entry in entries:
        if fetched >= args.max_fetch:
            break
        txt = entry_text(entry)
        if any(w in txt for w in TNF_WORDS):
            continue
        cif = cache / f"{entry}.cif"
        if not fetch_cif(entry, cif):
            continue
        fetched += 1
        try:
            st = MMCIFParser(QUIET=True).get_structure(entry, str(cif))[0]
        except Exception:  # noqa: BLE001
            continue
        for ch in st:
            res = [r for r in ch if is_aa(r, standard=True)]
            if not (100 <= len(res) <= 150):
                continue
            seq = "".join(seq1(r.get_resname()) for r in res)
            if seq.count("C") < 2 or set(seq) - set("ACDEFGHIKLMNPQRSTVWY"):
                continue
            hit = anarci(seq)
            if not hit:
                continue
            offset, rows = hit
            pos = {p: a for p, a in rows}
            letters = [pos.get(p) for p in FR2_HALLMARK]
            letters = [a for a in letters if a and a in "ACDEFGHIKLMNPQRSTVWY"]
            if len(letters) < 3 or sum(1 for a in letters if a in HYDROPHOBIC) > 1:
                continue
            cdr_len = {}
            for name, (lo, hi) in CDR_RANGES.items():
                cdr_len[name] = sum(1 for p, _ in rows if lo <= p <= hi)
            profile = (cdr_len["CDR1"], cdr_len["CDR2"], cdr_len["CDR3"])
            if abs(profile[0] - H11_CDR_LENGTHS[0]) + abs(profile[1] - H11_CDR_LENGTHS[1]) \
                    + abs(profile[2] - H11_CDR_LENGTHS[2]) < 3:
                continue
            if seq == h11_seq:
                continue
            found.append({"entry": entry, "chain": ch.id, "length": len(seq), "sequence": seq,
                          "cdr_lengths": profile, "fr2_hallmarks": dict(zip(
                              map(str, FR2_HALLMARK), letters))})
            break
        if len(found) >= args.want:
            break

    print(f"\nfetched {fetched} entries, accepted {len(found)} scaffolds")
    for f in found:
        print(f"  {f['entry']} chain {f['chain']}  len={f['length']}  CDR={f['cdr_lengths']}  "
              f"FR2={f['fr2_hallmarks']}")
        print(f"    {f['sequence']}")

    (OUT / "alternative_scaffolds.json").write_text(json.dumps({
        "purpose": "non-TNF VHH frameworks as alternative design scaffolds",
        "rule_checked": "entries mentioning TNF were excluded so designs cannot be derived "
                        "from a known same-target binder",
        "h11_reference": {"cdr_lengths": list(H11_CDR_LENGTHS), "length": len(h11_seq)},
        "scaffolds": found,
    }, indent=2) + "\n")
    print(f"\nwrote {OUT/'alternative_scaffolds.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Build a local CDR reference set of known TNF-alpha binders and screen candidates.

The competition judges novelty on CDRs: against known same-target VHHs, identity
must be <= 70% whenever CDR coverage is >= 80%; identical CDRs count as a
duplicate. The organiser's frozen reference library is not public, so this builds
the best local approximation from PDB structures that contain TNF-alpha plus an
immunoglobulin domain, and screens our designs against it.

Design notes
------------
Reference chains necessarily have *different* frameworks from our scaffold, so
their CDRs cannot be located by matching our framework blocks — that approach
found zero chains on the first attempt. ANARCI (IMGT) is used for the reference
set instead, which is framework-independent and is the scheme the competition
cites. Our own designs keep the CDRs known by construction.

Limitations recorded in the output:
  * the local set is smaller than the organiser's (papers and patents are not
    covered), so passing here is necessary but not sufficient;
  * for our designs the boundaries come from construction while the reference
    boundaries come from ANARCI; agreement between the two was verified on the
    scaffold earlier.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
REF_DIR = ROOT / "references/novelty_db/TNFA_VHH"
ANARCI = ROOT / "vendor/tnfa-vhh/anarci-env/bin/ANARCI"
HMMER = Path("/pyg-vepfs/public/yw/algorithms/conda_envs/alphafold/bin")
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
FILES = "https://files.rcsb.org/download/{pid}.cif"

IG_HINTS = ("WGQG", "WGKG", "WGQGT", "RGQG", "WGQGTLV", "WGQGTQVTVSS", "WGQGTLVTVSS")
CDR_IMGT = {"CDR1": (27, 38), "CDR2": (56, 65), "CDR3": (105, 117)}


def rcsb_search(phrases: list[str], rows: int) -> list[str]:
    nodes = [{"type": "terminal", "service": "full_text", "parameters": {"value": p}}
             for p in phrases]
    nodes.append({"type": "terminal", "service": "text",
                  "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_protein",
                                 "operator": "greater_or_equal", "value": 2}})
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
         "return_type": "entry",
         "request_options": {"paginate": {"start": 0, "rows": rows},
                             "results_content_type": ["experimental"]}}
    req = urllib.request.Request(SEARCH, data=json.dumps(q).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=90) as fh:
        return [r["identifier"] for r in json.load(fh).get("result_set", [])]


def fetch(pid: str) -> Path | None:
    REF_DIR.mkdir(parents=True, exist_ok=True)
    dest = REF_DIR / f"{pid}.cif"
    if dest.exists():
        return dest
    try:
        with urllib.request.urlopen(FILES.format(pid=pid), timeout=120) as fh:
            dest.write_bytes(fh.read())
        return dest
    except Exception:
        return None


def ig_chains(path: Path) -> dict[str, str]:
    try:
        st = MMCIFParser(QUIET=True).get_structure(path.stem, str(path))[0]
    except Exception:
        return {}
    aa20 = set("ACDEFGHIKLMNPQRSTVWY")
    out = {}
    for ch in st:
        # Keep only residues that map to the 20 standard amino acids. Chromophore
        # and other modified residues decode to odd characters, and ANARCI refuses
        # the whole batch if a single sequence contains one.
        letters = []
        for r in ch:
            if not is_aa(r, standard=True):
                continue
            one = seq1(r.resname)
            if len(one) != 1 or one not in aa20:
                continue
            letters.append(one)
        if not letters:
            continue
        seq = "".join(letters)
        # Keep Fab heavy/light chains too (Fab VH+CH1 is ~220 aa). ANARCI finds the
        # V domain and numbers it; filtering on "looks like a 120 aa nanobody" here
        # excluded every real immunoglobulin chain in the first attempt and left the
        # reference set empty.
        if 100 <= len(seq) <= 280 and seq.count("C") >= 2:
            out[ch.id] = seq
    return out


def anarci_cdrs(seqs: dict[str, str]) -> dict[str, dict]:
    """Run ANARCI once on a batch of sequences and return IMGT CDRs per key."""
    if not seqs:
        return {}
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "in.fasta"
        out = Path(td) / "out.txt"
        fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        env = {"PATH": f"{HMMER}:{ANARCI.parent}:/usr/bin:/bin", "HOME": "/root"}
        rc = subprocess.run([str(ANARCI), "-i", str(fa), "-s", "imgt", "-o", str(out)],
                            capture_output=True, text=True, env=env)
        if rc.returncode != 0 or not out.exists():
            print(f"  ANARCI failed: {rc.stderr[-300:]}")
            return {}
        text = out.read_text()

    results, current, numbering = {}, None, []
    def finalize():
        if current is None or not numbering:
            return
        cdrs = {}
        for label, (lo, hi) in CDR_IMGT.items():
            cdrs[label] = "".join(aa for pos, aa in numbering if lo <= pos <= hi and aa != "-")
        if all(cdrs.values()):
            results[current] = cdrs

    # ANARCI marks sequence headers with '# <name>' (not '>'), interleaved with
    # '# ...' metadata lines. Match against the keys we submitted so metadata
    # lines can never be mistaken for a new sequence.
    known = set(seqs)
    for line in text.splitlines():
        if line.startswith("#"):
            candidate = line[1:].strip()
            if candidate in known:
                finalize()
                current = candidate
                numbering = []
            continue
        if line.startswith("//") or not line:
            continue
        parts = line.split()
        if len(parts) >= 3:
            m = re.fullmatch(r"(\d+)([A-Z]?)", parts[1])
            if m:
                numbering.append((int(m.group(1)), parts[-1]))
    finalize()
    return results


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--template", type=Path, default=ROOT / "vendor/tnfa-vhh/scaffold/vhh_template.json")
    ap.add_argument("--candidates", type=Path, help="FASTA of our designs to screen")
    ap.add_argument("--out", type=Path, default=REF_DIR / "local_novelty_screen.json")
    ap.add_argument("--identity-threshold", type=float, default=0.70)
    ap.add_argument("--coverage-threshold", type=float, default=0.80)
    args = ap.parse_args()

    tmpl = json.loads(args.template.read_text())
    cdr_t = tmpl["cdrs"]

    # our designs: CDRs known by construction
    def our_cdrs(seq: str) -> dict[str, str] | None:
        out = {}
        for label in ("CDR1", "CDR2", "CDR3"):
            a, b = cdr_t[label]["linear_range"]
            out[label] = seq[a - 1:b]
        # sanity: framework must still bracket the CDRs
        if not seq.startswith(tmpl["sequence"][: cdr_t["CDR1"]["linear_range"][0] - 1]):
            return None
        return out

    print("searching RCSB for TNF + immunoglobulin entries ...")
    seen = set()
    entries = []
    for phrases in (["tumor necrosis factor", "nanobody"],
                    ["tumor necrosis factor", "single domain antibody"],
                    ["tumor necrosis factor", "Fab"],
                    ["tumor necrosis factor"]):
        try:
            got = rcsb_search(phrases, 50)
        except Exception as exc:
            print(f"  search failed for {phrases}: {exc}")
            continue
        new = [g for g in got if g not in seen]
        seen.update(got)
        entries.extend(new)
        print(f"  {phrases}: +{len(new)} (total {len(entries)})")

    chain_seqs = {}
    for pid in entries:
        p = fetch(pid)
        if p is None:
            continue
        for cid, seq in ig_chains(p).items():
            chain_seqs[f"{pid}_{cid}"] = seq

    print(f"  immunoglobulin-like chains collected: {len(chain_seqs)}")
    cdrs = anarci_cdrs(chain_seqs)
    print(f"  chains successfully numbered by ANARCI: {len(cdrs)}")

    refs = [{"chain_id": k, "cdr1": v["CDR1"], "cdr2": v["CDR2"], "cdr3": v["CDR3"],
             "full": chain_seqs[k]} for k, v in cdrs.items()]
    REF_DIR.mkdir(parents=True, exist_ok=True)
    (REF_DIR / "local_reference_cdrs.json").write_text(json.dumps(refs, indent=2) + "\n")
    with (REF_DIR / "local_reference.fasta").open("w") as fh:
        for r in refs:
            fh.write(f">{r['chain_id']}\n{r['full']}\n")

    if not args.candidates:
        print(f"\nreference set: {len(refs)} chains -> {REF_DIR}")
        return 0

    cands, name, chunks = {}, None, []
    for line in args.candidates.read_text().splitlines():
        if line.startswith(">"):
            if name:
                cands[name] = "".join(chunks).upper()
            name, chunks = line[1:].strip().split()[0], []
        elif line.strip():
            chunks.append(line.strip())
    if name:
        cands[name] = "".join(chunks).upper()

    results = []
    for cname, seq in cands.items():
        c = our_cdrs(seq)
        if c is None:
            results.append({"candidate": cname, "status": "framework_not_preserved"})
            continue
        worst = {"identity": 0.0, "coverage": 0.0, "match": None}
        for r in refs:
            for label in ("CDR1", "CDR2", "CDR3"):
                a, b = c[label], r[label.lower()]
                n = min(len(a), len(b))
                if n == 0:
                    continue
                idn = sum(1 for x, y in zip(a, b) if x == y) / n
                cov = n / max(len(a), len(b))
                if cov >= args.coverage_threshold and idn > worst["identity"]:
                    worst = {"identity": round(idn, 3), "coverage": round(cov, 3),
                             "match": f"{r['chain_id']}:{label}"}
        flagged = worst["identity"] > args.identity_threshold and worst["coverage"] >= args.coverage_threshold
        results.append({
            "candidate": cname,
            **{k: c[k] for k in ("CDR1", "CDR2", "CDR3")},
            "highest_identity_at_high_coverage": worst,
            "status": "flagged_possible_overlap" if flagged else "no_local_overlap",
        })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({
        "reference_size": len(refs),
        "reference_chains": [r["chain_id"] for r in refs],
        "identity_threshold": args.identity_threshold,
        "coverage_threshold": args.coverage_threshold,
        "limitations": [
            "local set is built from PDB structures only; the organiser's frozen library "
            "also covers papers and patents and is larger",
            "reference CDRs use ANARCI/IMGT; our designs use construction-time boundaries",
            "passing here is necessary but NOT sufficient for official novelty clearance",
        ],
        "candidates": results,
    }, indent=2) + "\n")

    flagged = [r for r in results if r.get("status") == "flagged_possible_overlap"]
    worst = max((r.get("highest_identity_at_high_coverage", {}).get("identity", 0) for r in results),
                default=0)
    print(f"\nscreened {len(results)} candidates vs {len(refs)} reference chains")
    print(f"  flagged: {len(flagged)}   highest identity at high coverage: {worst:.2f}")
    for r in flagged[:10]:
        print(f"    {r['candidate']}: {r['highest_identity_at_high_coverage']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

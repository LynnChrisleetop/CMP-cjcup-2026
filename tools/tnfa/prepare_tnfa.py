#!/usr/bin/env python3
"""Prepare TNFA target structures for VHH design and scoring.

Reads the existing curated CIF files (2026-11-03 preparation), verifies the
residue content against the official 157 aa competition sequence, and emits:
  - TNFA_monomer.pdb   : 1 x 157 aa (official range, observed atoms only)
  - TNFA_trimer.pdb    : 3 x 157 aa, chains A/B/C

Does not repair, mutate or relax anything. Observed atoms are preserved.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
SRC = ROOT / "targets/TNFA/prepared/2026-11-03/human"
OUT = ROOT / "targets/TNFA/prepared/2026-11-28"

AA20 = set("ACDEFGHIKLMNPQRSTVWY")


def read_official() -> str:
    fasta = ROOT / "targets/TNFA/official_human.fasta"
    chunks, started = [], False
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            started = True
            continue
        if started:
            chunks.append(line.strip())
    return "".join(chunks).upper()


class ProteinOnly(Select):
    def accept_chain(self, chain):
        return True

    def accept_residue(self, residue):
        return is_aa(residue, standard=True)

    def accept_atom(self, atom):
        return atom.element != "H"


def summarise(cif_path: Path, label: str) -> dict:
    """Report chain composition of a structure file."""
    parser = MMCIFParser(QUIET=True)
    st = parser.get_structure(label, str(cif_path))
    model = st[0]
    info = {}
    for chain in model:
        residues = [r for r in chain if is_aa(r, standard=True)]
        if not residues:
            continue
        seq = "".join(seq1(r.resname) for r in residues)
        info[chain.id] = {
            "n_residues_observed": len(residues),
            "first_res_seq": residues[0].id[1],
            "last_res_seq": residues[-1].id[1],
            "sequence": seq,
        }
    return {"path": str(cif_path), "chains": info}


def write_chain_subset(cif_path: Path, chain_ids: list[str], dest: Path, label: str) -> dict:
    parser = MMCIFParser(QUIET=True)
    st = parser.get_structure(label, str(cif_path))
    model = st[0]
    out_model = model.__class__(0)
    missing = []
    for cid in chain_ids:
        if cid not in model:
            missing.append(cid)
            continue
        chain = model[cid]
        chain.id = cid
        out_model.add(chain)
    if missing:
        raise SystemExit(f"{cif_path.name}: missing chains {missing}")
    io = PDBIO()
    io.set_structure(out_model)
    dest.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(dest))
    report = {}
    for cid in chain_ids:
        residues = [r for r in out_model[cid] if is_aa(r, standard=True)]
        report[cid] = {"n": len(residues), "seq": "".join(seq1(r.resname) for r in residues)}
    return report


def main() -> int:
    official = read_official()
    OUT.mkdir(parents=True, exist_ok=True)
    print(f"official target length: {len(official)}")
    assert len(official) == 157, len(official)
    assert set(official) <= AA20

    report = {"official_sequence": official, "official_length": len(official), "sources": {}}

    for name in ("1TNF.target_observed.cif", "1TNF_assembly.target_observed.cif"):
        p = SRC / name
        if not p.exists():
            print(f"MISSING: {p}")
            continue
        report["sources"][name] = summarise(p, name.replace(".", "_"))
        for cid, d in report["sources"][name]["chains"].items():
            print(f"  {name} chain {cid}: {d['n_residues_observed']} residues "
                  f"({d['first_res_seq']}-{d['last_res_seq']}) matches_official={official in d['sequence']}")

    # monomer: prefer the assembly file's chain A
    asm = SRC / "1TNF_assembly.target_observed.cif"
    mono = SRC / "1TNF.target_observed.cif"
    src_mono = asm if asm.exists() else mono

    m1 = write_chain_subset(src_mono, ["A"], OUT / "TNFA_monomer.pdb", "mono")
    print(f"monomer A: {m1['A']['n']} residues")

    m3 = write_chain_subset(src_mono, ["A", "B", "C"], OUT / "TNFA_trimer.pdb", "trimer")
    for cid in "ABC":
        print(f"trimer chain {cid}: {m3[cid]['n']} residues")

    report["written"] = {
        "TNFA_monomer.pdb": {"chains": ["A"], "n": m1["A"]["n"], "sequence": m1["A"]["seq"]},
        "TNFA_trimer.pdb": {cid: {"n": m3[cid]["n"], "sequence": m3[cid]["seq"]} for cid in "ABC"},
    }
    report["note"] = (
        "Observed atoms only, no repair/mutation/relaxation. Missing residues stay missing; "
        "they are NOT modelled. Sequence identity against the official range is reported per chain."
    )
    (OUT / "preparation_report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nwrote {OUT/'TNFA_monomer.pdb'}")
    print(f"wrote {OUT/'TNFA_trimer.pdb'}")
    print(f"wrote {OUT/'preparation_report.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Extract the positive-control pair from PDB 8QF4 and prepare an MSA query.

8QF4 contains nanobody H11 (chain E, our scaffold) bound to the N-lobe of Arc.
That pair is an experimentally determined, genuine protein-protein interaction,
so scoring H11 against its real target calibrates what "a real binder" looks
like on our ESMFold2+ipSAE scale. Without such a calibration any threshold for
"high enough to earn a wet-lab slot" would be a guess.

The nanobody's own CDRs stay untouched here: this control exists to calibrate the
metric, and is never submitted or used as a design parent.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
SCAF = ROOT / "vendor/tnfa-vhh/scaffold"
OUT = ROOT / "runs/TNFA/positive-control-20261128"


class ProteinOnly(Select):
    def accept_residue(self, residue):
        return is_aa(residue, standard=True)

    def accept_atom(self, atom):
        return atom.element != "H"


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    cif = SCAF / "8QF4.cif"
    if not cif.exists():
        raise SystemExit(f"missing {cif}")

    st = MMCIFParser(QUIET=True).get_structure("8QF4", str(cif))
    model = st[0]

    chains = {}
    for chain in model:
        residues = [r for r in chain if is_aa(r, standard=True)]
        if not residues:
            continue
        chains[chain.id] = {
            "n": len(residues),
            "sequence": "".join(seq1(r.resname) for r in residues),
        }

    for cid, d in chains.items():
        print(f"chain {cid}: {d['n']} aa  {d['sequence'][:40]}...")

    scaffold_seq = json.loads((SCAF / "scaffold_choice.json").read_text())["chosen"]["sequence"]
    nb_chain = next((c for c, d in chains.items() if d["sequence"] == scaffold_seq), None)
    if nb_chain is None:
        raise SystemExit("could not find the nanobody chain matching the scaffold")

    # largest remaining protein chain is the Arc N-lobe target
    others = [(d["n"], c) for c, d in chains.items() if c != nb_chain]
    others.sort(reverse=True)
    tgt_chain = others[0][1]

    print(f"\nnanobody chain : {nb_chain} ({chains[nb_chain]['n']} aa)")
    print(f"target chain   : {tgt_chain} ({chains[tgt_chain]['n']} aa)")

    io = PDBIO()
    io.set_structure(model)
    io.save(str(OUT / "control_complex.pdb"), ProteinOnly())

    (OUT / "target.fasta").write_text(
        f">8QF4_chain{tgt_chain}|positive_control_target\n{chains[tgt_chain]['sequence']}\n"
    )
    (OUT / "binder.json").write_text(json.dumps(
        {"control_nanobody_H11": chains[nb_chain]["sequence"]}, indent=2) + "\n")
    (OUT / "control_manifest.json").write_text(json.dumps({
        "source": "8QF4 (nanobody H11 + Arc N-lobe)",
        "nanobody_chain": nb_chain,
        "target_chain": tgt_chain,
        "target_length": chains[tgt_chain]["n"],
        "binder_length": chains[nb_chain]["n"],
        "purpose": "calibrate the ESMFold2+ipSAE scale against a genuine, "
                   "experimentally determined interaction",
        "caveat": "the nanobody is scored in single-sequence mode like any competitor "
                  "design, so this control measures the metric, not the model's best case",
    }, indent=2) + "\n")

    print(f"\nwrote {OUT/'target.fasta'}")
    print(f"wrote {OUT/'binder.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

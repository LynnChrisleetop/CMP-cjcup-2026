#!/usr/bin/env python3
"""Build the RFdiffusion input for motif-scaffolded VHH design.

Layout
------
  chains A/B/C : the 1TNF trimer, kept fixed (the target)
  chain V      : the VHH framework scaffold (8QF4 chain E), renumbered 1..127
                 and translated away from the target so the starting model has
                 no clashes.

RFdiffusion keeps only the framework residues named in the contig string; the CDR
positions between them are rebuilt. Because the two canonical cysteines sit
inside the FR1 and FR3 motifs, they are held as fixed structure *and* fixed
sequence, so the disulfide cannot be destroyed by the design.

The PDB is assembled as text rather than by transplanting Biopython objects: the
scaffold chain comes from a different structure, and hand-building the records is
both simpler and leaves no doubt about numbering or chain ids.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")


def pdb_line(serial: int, atom, resname: str, chain: str, resseq: int, element: str) -> str:
    x, y, z = atom.coord
    name = atom.get_name()
    name_field = f" {name:<3s}" if len(name) < 4 else name[:4]
    return (f"ATOM  {serial:5d} {name_field} {resname:>3s} {chain}{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.00:6.2f}{0.00:6.2f}          {element:>2s}\n")


def occupancy(atom) -> str:
    return atom.element.strip().upper() or "C"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", type=Path, default=ROOT / "targets/TNFA/prepared/2026-11-28/TNFA_trimer.pdb")
    ap.add_argument("--scaffold-cif", type=Path, default=ROOT / "vendor/tnfa-vhh/scaffold/8QF4.cif")
    ap.add_argument("--scaffold-chain", default="E")
    ap.add_argument("--template", type=Path, default=ROOT / "vendor/tnfa-vhh/scaffold/vhh_template.json")
    ap.add_argument("--out", type=Path, default=ROOT / "runs/TNFA/rfdiffusion-20261128/input_tnfa_vhh.pdb")
    ap.add_argument("--offset", type=float, default=38.0)
    args = ap.parse_args()

    tmpl = json.loads(args.template.read_text())
    cdrs = tmpl["cdrs"]
    fr = {
        "FR1": (1, cdrs["CDR1"]["linear_range"][0] - 1),
        "FR2": (cdrs["CDR1"]["linear_range"][1] + 1, cdrs["CDR2"]["linear_range"][0] - 1),
        "FR3": (cdrs["CDR2"]["linear_range"][1] + 1, cdrs["CDR3"]["linear_range"][0] - 1),
        "FR4": (cdrs["CDR3"]["linear_range"][1] + 1, tmpl["length"]),
    }
    loops = {"CDR1": "7-13", "CDR2": "7-11", "CDR3": "8-22"}

    # --- target lines, preserved verbatim (it is already a curated, clean PDB)
    target_lines = []
    res_counts = {}
    for line in args.target.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            target_lines.append(line)
            cid = line[21]
            res_counts[cid] = res_counts.get(cid, 0)
    seen = set()
    for line in target_lines:
        key = (line[21], line[22:27])
        if key not in seen:
            seen.add(key)
            res_counts[line[21]] = res_counts.get(line[21], 0) + 1
    if sorted(res_counts) != ["A", "B", "C"]:
        raise SystemExit(f"unexpected target chains {res_counts}")

    # --- scaffold
    sc = MMCIFParser(QUIET=True).get_structure("s", str(args.scaffold_cif))[0]
    if args.scaffold_chain not in sc:
        raise SystemExit(f"chain {args.scaffold_chain} absent")
    scaf_res = [r for r in sc[args.scaffold_chain] if is_aa(r, standard=True)]
    scaf_seq = "".join(seq1(r.resname) for r in scaf_res)
    if scaf_seq != tmpl["sequence"]:
        raise SystemExit("scaffold sequence does not match template")

    heavy = [a.coord for r in scaf_res for a in r if a.element.strip().upper() != "H"]
    scaf_c = np.mean(heavy, axis=0)
    tgt_heavy = []
    for line in target_lines:
        tgt_heavy.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    tgt_c = np.mean(np.array(tgt_heavy), axis=0)
    shift = np.array([args.offset, 0.0, 0.0])

    lines = []
    serial = 0
    # Rewrite the serial field for the target too: PDB serials are a 5-character
    # field, so continuing from a large offset overflows to 6 digits and shifts
    # every following column by one. A single running counter avoids that.
    #
    # The 1TNF-derived target is numbered 6..157 with internal gaps. RFdiffusion
    # contig motif ranges must name residues that actually exist, so both the
    # numbering and the epitope lists are remapped to a contiguous 1..N index.
    remap: dict[tuple[str, int], int] = {}
    counters: dict[str, int] = {}
    seen_res: set[tuple[str, str]] = set()
    for line in target_lines:
        cid = line[21]
        reskey = (cid, line[22:27])
        if reskey not in seen_res:
            seen_res.add(reskey)
            counters[cid] = counters.get(cid, 0) + 1
            remap[(cid, int(line[22:26]))] = counters[cid]
        newnum = remap[(cid, int(line[22:26]))]
        serial += 1
        lines.append(f"ATOM  {serial:5d}" + line[11:22] + f"{newnum:4d}" + line[26:])
    for i, res in enumerate(scaf_res, 1):
        resname = res.get_resname()
        for atom in res:
            if atom.element.strip().upper() == "H":
                continue
            serial += 1
            new = atom.copy()
            new.coord = atom.coord - scaf_c + tgt_c + shift
            lines.append(pdb_line(serial, new, resname, "V", i, occupancy(atom)))
    lines.append("END\n")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("".join(l if l.endswith("\n") else l + "\n" for l in lines))

    contig = (f"V{fr['FR1'][0]}-{fr['FR1'][1]}/{loops['CDR1']}/"
              f"V{fr['FR2'][0]}-{fr['FR2'][1]}/{loops['CDR2']}/"
              f"V{fr['FR3'][0]}-{fr['FR3'][1]}/{loops['CDR3']}/"
              f"V{fr['FR4'][0]}-{fr['FR4'][1]}/0 "
              f"A1-{res_counts['A']}/0 B1-{res_counts['B']}/0 C1-{res_counts['C']}")

    meta = {
        "input_pdb": str(args.out),
        "contig": contig,
        "framework_segments": fr,
        "designed_loops": loops,
        "fixed_framework_residues": sum(b - a + 1 for a, b in fr.values()),
        "scaffold_length": tmpl["length"],
        "target_residue_counts": res_counts,
        "residue_remap_chainA": {str(k[1]): v for k, v in sorted(remap.items()) if k[0] == "A"},
        "canonical_disulfide_note": (
            "Cys23 and Cys104 lie inside the FR1 and FR3 motifs, which RFdiffusion holds as "
            "fixed structure and fixed sequence, so the disulfide is preserved by construction"
        ),
        "total_chain_length": (sum(b - a + 1 for a, b in fr.values())
                               + 10 + 9 + 15),  # midpoint of each designed loop range
    }

    # Remap the SASA epitopes into the new contiguous numbering so hotspots and
    # later analysis use one consistent scheme.
    epi_path = ROOT / "runs/TNFA/epitopes-20261128/epitopes_sasa.json"
    if epi_path.exists():
        epi = json.loads(epi_path.read_text())
        shifted = []
        for e in epi["epitopes"]:
            new = [remap.get((e["chain"], r)) for r in e["residues"]]
            new = [r for r in new if r is not None]
            shifted.append({
                "name": e["name"],
                "style": e["style"],
                "original_residues": e["residues"],
                "renumbered_residues": new,
                "n_residues": len(new),
                "mean_rsa": e.get("mean_rsa"),
            })
        meta["epitopes_renumbered"] = shifted
        print("\nepitopes in renumbered coordinates:")
        for s in shifted:
            print(f"  {s['name']:<8} {s['renumbered_residues']}")

    (args.out.parent / "contig.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"wrote {args.out}  ({len(lines)} lines)")
    print(f"target chains: {res_counts}")
    print(f"contig: {contig}")
    print(f"fixed framework residues: {meta['fixed_framework_residues']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

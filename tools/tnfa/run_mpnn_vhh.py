#!/usr/bin/env python3
"""Run ProteinMPNN on RFdiffusion VHH backbones, designing only the CDR loops.

RFdiffusion returns backbones whose designed positions carry a glycine
placeholder; the sequence has to come from an inverse-folding model. The
framework must be held fixed so that:

  * the two canonical cysteines (inside FR1 and FR3) survive,
  * the Ig core and the VHH hallmark residues survive,
  * CDR boundaries are known by construction rather than re-annotated.

Fixed positions are derived by locating FR1..FR4 in the backbone, not assumed,
so a design whose framework drifted is rejected instead of silently scored.
Cysteine is omitted from the designable set, so the only cysteines in the output
are the two framework ones.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
MPNN = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/ProteinMPNN")


def read_chain_seq(pdb: Path, chain: str) -> str:
    three2one = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
        "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
        "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    }
    seen, out = [], []
    for line in pdb.read_text().splitlines():
        if not line.startswith("ATOM") or line[21] != chain:
            continue
        resnum = line[22:26].strip()
        if resnum and (not seen or seen[-1] != resnum):
            seen.append(resnum)
            out.append(three2one.get(line[17:20], "X"))
    return "".join(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--backbone-dir", type=Path, required=True)
    ap.add_argument("--template", type=Path, default=ROOT / "vendor/tnfa-vhh/scaffold/vhh_template.json")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--num-seq", type=int, default=8)
    ap.add_argument("--temp", type=float, default=0.1)
    ap.add_argument("--chain", default="V")
    args = ap.parse_args()

    tmpl = json.loads(args.template.read_text())
    cdrs = tmpl["cdrs"]
    fr = [
        tmpl["sequence"][: cdrs["CDR1"]["linear_range"][0] - 1],
        tmpl["sequence"][cdrs["CDR1"]["linear_range"][1]: cdrs["CDR2"]["linear_range"][0] - 1],
        tmpl["sequence"][cdrs["CDR2"]["linear_range"][1]: cdrs["CDR3"]["linear_range"][0] - 1],
        tmpl["sequence"][cdrs["CDR3"]["linear_range"][1]:],
    ]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    bbdir = args.out_dir / "backbones"
    bbdir.mkdir(exist_ok=True)

    pdbs = sorted(args.backbone_dir.glob("*.pdb"))
    if not pdbs:
        raise SystemExit(f"no PDBs in {args.backbone_dir}")

    fixed_positions = {}
    accepted, rejected = [], []
    for p in pdbs:
        seq = read_chain_seq(p, args.chain)
        if not seq:
            rejected.append((p.name, "no design chain"))
            continue
        # locate framework blocks in order
        spans, cursor = [], 0
        ok = True
        for k, frag in enumerate(fr):
            idx = seq.find(frag, cursor)
            if idx < 0:
                ok = False
                break
            spans.append((idx, idx + len(frag)))
            cursor = idx + len(frag)
        if not ok:
            rejected.append((p.name, f"framework block {k+1} not found"))
            continue
        fixed = []
        for start, end in spans:
            fixed.extend(range(start + 1, end + 1))   # 1-based inclusive
        loop_spans = []
        prev_end = 0
        for start, end in spans:
            if start > prev_end:
                loop_spans.append((prev_end + 1, start))
            prev_end = end
        if prev_end < len(seq):
            loop_spans.append((prev_end + 1, len(seq)))
        fixed_positions[p.stem] = {args.chain: fixed}
        dest = bbdir / p.name
        dest.write_text(p.read_text())
        accepted.append({
            "pdb": p.name,
            "design_length": len(seq),
            "fixed_residues": len(fixed),
            "designed_residues": len(seq) - len(fixed),
            "designed_spans": loop_spans,
            "sequence_placeholder": seq,
        })

    print(f"accepted {len(accepted)}/{len(pdbs)} backbones; rejected {len(rejected)}")
    for name, why in rejected[:5]:
        print(f"  reject {name}: {why}")
    if not accepted:
        raise SystemExit("no usable backbones")

    fixed_path = args.out_dir / "fixed_positions.jsonl"
    fixed_path.write_text(json.dumps(fixed_positions) + "\n")
    (args.out_dir / "backbone_manifest.json").write_text(json.dumps(accepted, indent=2) + "\n")

    out_seqs = args.out_dir / "mpnn"
    binders = {}
    # ProteinMPNN's --pdb_path takes one file; loop so a batch of RFdiffusion
    # backbones can be processed without a directory argument.
    for entry in accepted:
        pdb_file = bbdir / entry["pdb"]
        one_fixed = args.out_dir / f"fixed_{Path(entry['pdb']).stem}.jsonl"
        one_fixed.write_text(json.dumps({Path(entry['pdb']).stem: fixed_positions[Path(entry['pdb']).stem]}) + "\n")
        sub_out = out_seqs / Path(entry["pdb"]).stem
        cmd = [
            "/pyg-vepfs/public/yw/algorithms/conda_envs/proteinmpnn/bin/python",
            str(MPNN / "protein_mpnn_run.py"),
            "--pdb_path", str(pdb_file),
            "--pdb_path_chains", args.chain,
            "--fixed_positions_jsonl", str(one_fixed),
            "--num_seq_per_target", str(args.num_seq),
            "--sampling_temp", str(args.temp),
            "--omit_AAs", "C",
            "--batch_size", "1",
            "--out_folder", str(sub_out),
            "--model_name", "v_48_020",
            "--seed", "42",
        ]
        rc = subprocess.run(cmd, capture_output=True, text=True)
        if rc.returncode != 0:
            print(f"  proteinmpnn FAILED for {entry['pdb']}")
            print(rc.stderr[-1500:])
            continue

        design_len = entry["design_length"]
        fa_dir = sub_out / "seqs"
        for fa in sorted(fa_dir.glob("*.fa")):
            lines = fa.read_text().splitlines()
            records, header, seq_chunks = [], None, []
            for line in lines:
                if line.startswith(">"):
                    if header is not None:
                        records.append((header, "".join(seq_chunks)))
                    header, seq_chunks = line[1:].strip(), []
                elif line.strip() and header is not None:
                    seq_chunks.append(line.strip())
            if header is not None:
                records.append((header, "".join(seq_chunks)))
            # the first record is the native placeholder; T= records are samples
            sampled = [r for r in records if r[0].startswith("T=")]
            for k, (hdr, full) in enumerate(sampled, 1):
                vhh = full[:design_len]
                binders[f"{Path(entry['pdb']).stem}_s{k:02d}"] = vhh
        print(f"  {entry['pdb']}: {len([r for r in binders if r.startswith(Path(entry['pdb']).stem)])} sequences")

    (args.out_dir / "binders.json").write_text(json.dumps(binders, indent=2) + "\n")
    print(f"\nextracted {len(binders)} designed sequences from {len(accepted)} backbones")
    for k, v in list(binders.items())[:3]:
        print(f"  {k}: len={len(v)} Cys={v.count('C')} {v[:45]}...")
    return 0 if binders else 1


if __name__ == "__main__":
    sys.exit(main())

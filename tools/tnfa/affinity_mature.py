#!/usr/bin/env python3
"""In-silico affinity maturation of one of our own designs.

Takes a predicted binder-target complex for a design we already made, and runs
ProteinMPNN on the binder with only the CDR loops designable. The framework and
both canonical cysteines stay fixed, so the output remains a valid VHH that is a
direct descendant of our own sequence.

This is allowed by the competition rules: the prohibition is on starting from
known same-target positives or on affinity-maturing an existing known binder.
rim-1_87 is our own de novo design, never observed in any database.

Why ANARCI instead of the scaffold template's linear ranges: BoltzGen was free to
change CDR lengths (the design string allows CDR3 8..22), and rim-1_87 indeed has
CDR1 13, CDR2 10, CDR3 12 where the template has 8, 8, 19. Fixed linear ranges
would therefore fix the wrong residues. IMGT numbering is length-invariant.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
MPNN = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/ProteinMPNN")
MPNN_PY = "/pyg-vepfs/public/yw/algorithms/conda_envs/proteinmpnn/bin/python"
ANARCI = ROOT / "vendor/tnfa-vhh/anarci-env/bin/ANARCI"
HMMER = Path("/pyg-vepfs/public/yw/algorithms/conda_envs/alphafold/bin")

THREE2ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
             "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
             "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
             "TYR": "Y", "VAL": "V"}

# IMGT CDR ranges: CDR1 27-38, CDR2 56-65, CDR3 105-117
CDR_RANGES = {"CDR1": (27, 38), "CDR2": (56, 65), "CDR3": (105, 117)}


def read_chain(pdb: Path, chain: str):
    """Return (sequence, residue_numbers_in_file_order)."""
    order, seen = [], {}
    for line in pdb.read_text().splitlines():
        if not line.startswith("ATOM") or line[21] != chain:
            continue
        resnum = int(line[22:26])
        name = line[17:20].strip()
        if resnum not in seen:
            seen[resnum] = THREE2ONE.get(name, "X")
            order.append(resnum)
    return "".join(seen[r] for r in order), order


def anarci_imgt(seq: str) -> list[tuple[int, str]]:
    """Return [(imgt_position_int, aa)] aligned one-to-one with seq.

    ANARCI with insertion codes emits rows such as 'H 111 A S', and the raw output
    can carry spacer rows. Rather than trusting the row count, the parsed letters
    are matched against the input sequence so the alignment is exact by
    construction; any disagreement aborts instead of silently shifting the CDRs.
    """
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "in.fasta"
        out = Path(td) / "out.txt"
        fa.write_text(f">q\n{seq}\n")
        env = {"PATH": f"{HMMER}:{ANARCI.parent}:/usr/bin:/bin", "HOME": "/root"}
        rc = subprocess.run([str(ANARCI), "-i", str(fa), "-s", "imgt", "-o", str(out)],
                            capture_output=True, text=True, env=env)
        if rc.returncode != 0 or not out.exists():
            raise SystemExit(f"ANARCI failed: {rc.stderr[-400:]}")
        text = out.read_text()

    AA20 = set("ACDEFGHIKLMNPQRSTVWY")
    rows: list[tuple[int, str]] = []
    for line in text.splitlines():
        if line.startswith("#") or line.startswith("//") or not line.strip():
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        aa = parts[-1]
        if aa not in AA20:          # spacer / '?' / '-' rows
            continue
        m = re.fullmatch(r"(\d+)([A-Za-z]?)", parts[1])
        if m:
            rows.append((int(m.group(1)), aa))

    if len(rows) == len(seq) and "".join(a for _, a in rows) == seq:
        return 0, rows

    # ANARCI numbers the immunoglobulin domain only: unnumbered N- or C-terminal
    # residues are dropped, and gap rows such as 'H 10 -' are not residues. Since
    # the numbered block is contiguous, locate it by exact substring match rather
    # than assuming it starts at residue 1.
    letters = "".join(a for _, a in rows)
    if letters:
        start = seq.find(letters)
        if start >= 0:
            return start, rows
    raise SystemExit(
        f"ANARCI alignment failed: the numbered block of {len(rows)} residues "
        f"({letters[:30]}...) is not a contiguous substring of the {len(seq)} aa input")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--complex", type=Path, required=True, help="predicted binder-target PDB")
    ap.add_argument("--binder-chain", default="B")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--num-seq", type=int, default=32)
    ap.add_argument("--temp", type=float, default=0.15)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    seq, resnums = read_chain(args.complex, args.binder_chain)
    print(f"binder chain {args.binder_chain}: {len(seq)} aa, {len(resnums)} residues in file")

    offset, imgt = anarci_imgt(seq)
    if offset:
        print(f"  ANARCI left {offset} N-terminal residue(s) unnumbered "
              f"({seq[:offset]}); they are kept fixed")
    designable_linear, cdr_map = [], {}
    for k, (pos, aa) in enumerate(imgt):
        i = offset + k + 1          # 1-based position in the full input sequence
        for name, (lo, hi) in CDR_RANGES.items():
            if lo <= pos <= hi:
                designable_linear.append(i)
                cdr_map.setdefault(name, []).append(i)
                break

    print(f"  designable (CDR) positions: {len(designable_linear)}"
          f"  CDR1={len(cdr_map.get('CDR1', []))} CDR2={len(cdr_map.get('CDR2', []))}"
          f" CDR3={len(cdr_map.get('CDR3', []))}")

    designable_resnums = {resnums[i - 1] for i in designable_linear}
    fixed_resnums = [r for r in resnums if r not in designable_resnums]
    cys_positions = [offset + k + 1 for k, (p, a) in enumerate(imgt) if a == "C"]
    print(f"  fixed residues: {len(fixed_resnums)}; cysteines at linear "
          f"{cys_positions} are fixed: "
          f"{all(i in fixed_resnums for i in (resnums[j-1] for j in cys_positions))}")

    # ProteinMPNN keys fixed_positions by the PDB file's basename without extension
    # (not by the directory name), so it must be 'model' for a file called model.pdb.
    stem = args.complex.stem
    label = args.complex.parent.name
    fixed_json = args.out_dir / f"fixed_{label}.jsonl"
    fixed_json.write_text(json.dumps({stem: {args.binder_chain: fixed_resnums}}) + "\n")

    sub_out = args.out_dir / "mpnn" / label
    cmd = [MPNN_PY, str(MPNN / "protein_mpnn_run.py"),
           "--pdb_path", str(args.complex),
           "--pdb_path_chains", args.binder_chain,
           "--fixed_positions_jsonl", str(fixed_json),
           "--num_seq_per_target", str(args.num_seq),
           "--sampling_temp", str(args.temp),
           "--omit_AAs", "C",
           "--batch_size", "1",
           "--out_folder", str(sub_out),
           "--model_name", "v_48_020",
           "--seed", str(args.seed)]
    rc = subprocess.run(cmd, capture_output=True, text=True)
    if rc.returncode != 0:
        print("proteinmpnn FAILED")
        print(rc.stderr[-2000:])
        return 1

    binders = {}
    for fa in sorted((sub_out / "seqs").glob("*.fa")):
        header, chunks, records = None, [], []
        for line in fa.read_text().splitlines():
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header, chunks = line[1:].strip(), []
            elif line.strip() and header is not None:
                chunks.append(line.strip())
        if header is not None:
            records.append((header, "".join(chunks)))
        sampled = [r for r in records if r[0].startswith("T=")]
        for k, (hdr, full) in enumerate(sampled, 1):
            vhh = full[: len(seq)]
            # only accept variants that changed CDRs and nothing else
            if any(vhh[i - 1] != seq[i - 1] for i in fixed_resnums if i - 1 < len(seq)):
                continue
            binders[f"{label}_am{k:02d}"] = vhh

    (args.out_dir / "binders.json").write_text(json.dumps(binders, indent=2) + "\n")
    # record what was designable so the run is auditable
    (args.out_dir / "design_spec.json").write_text(json.dumps({
        "parent": label,
        "parent_sequence": seq,
        "binder_chain": args.binder_chain,
        "designable_residues": sorted(designable_resnums),
        "cdr_linear_positions": cdr_map,
        "fixed_count": len(fixed_resnums),
        "proteinmpnn": {"model": "v_48_020", "temp": args.temp, "num_seq": args.num_seq,
                        "omit_AAs": "C", "seed": args.seed},
    }, indent=2) + "\n")

    print(f"\n  variants passing the fixed-position check: {len(binders)}")
    for k, v in list(binders.items())[:4]:
        diff = sum(1 for a, b in zip(seq, v) if a != b)
        print(f"    {k}: {diff} substitutions vs parent")
    print(f"  wrote {args.out_dir/'binders.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

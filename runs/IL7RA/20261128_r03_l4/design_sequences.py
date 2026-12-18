#!/usr/bin/env python3
"""Soluble ProteinMPNN for G0-passing r03 backbones, then CPU screens."""
import math, os, re, subprocess
from collections import Counter
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/IL7RA/20261128_r03_l4")
PY = "/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/modern-reuse-env/bin/python"
MPNN = "/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/ProteinMPNN/protein_mpnn_run.py"
HYDRO = set("AILMFVWY")
CHARGED = set("DEKR")
SKIP = {"pd_5"}

def stats(seq):
    n = len(seq)
    c = Counter(seq)
    hydro = sum(c[a] for a in HYDRO) / n
    chg = sum(c[a] for a in CHARGED) / n
    ent = -sum((v / n) * math.log2(v / n) for v in c.values())
    run = longest = 1
    for i in range(1, n):
        if seq[i] == seq[i - 1]:
            run += 1
            longest = max(longest, run)
        else:
            run = 1
    return hydro, chg, ent, len(c), longest, max(c.values()) / n

def passes(row):
    hydro, chg, ent, distinct, homo, frac = row
    return (hydro >= 0.39 and chg <= 0.49 and ent >= 3.06
            and distinct >= 13 and homo <= 3 and frac <= 0.29)

def main():
    pdbs = sorted(ROOT.glob("pd_*.pdb"), key=lambda p: int(p.stem.split("_")[1]))
    rows = []
    selected = []
    for pdb in pdbs:
        name = pdb.stem
        if name in SKIP:
            continue
        dest = ROOT / "mpnn" / name
        fa = dest / "seqs" / f"{name}.fa"
        if not fa.exists():
            dest.mkdir(parents=True, exist_ok=True)
            cmd = [PY, "-u", MPNN, "--pdb_path", str(pdb), "--pdb_path_chains", "B",
                   "--out_folder", str(dest), "--num_seq_per_target", "8",
                   "--sampling_temp", "0.15 0.25 0.35", "--batch_size", "1",
                   "--use_soluble_model", "--model_name", "v_48_020",
                   "--omit_AAs", "C", "--seed", "9405"]
            env = dict(os.environ, CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="4")
            with (dest / "mpnn.log").open("w") as log:
                subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True, env=env)
        lines = fa.read_text().splitlines()
        best = None
        for meta, seq in zip(lines[2::2], lines[3::2]):
            seq = seq.strip().split("/")[-1]
            if len(seq) != 85 or set(seq) - set("ACDEFGHIKLMNPQRSTVWY"):
                continue
            score = float(re.search(r"(?<!global_)score=([0-9.]+)", meta).group(1))
            hydro, chg, ent, distinct, homo, frac = stats(seq)
            ok = passes((hydro, chg, ent, distinct, homo, frac))
            rows.append((name, f"{score:.4f}", f"{hydro:.3f}", f"{chg:.3f}", f"{ent:.3f}",
                         str(distinct), str(homo), f"{frac:.3f}", "yes" if ok else "no", seq))
            if ok and (best is None or score < best[0]):
                best = (score, seq, hydro, chg, ent)
        if best:
            selected.append((name, best))
            print(f"{name} selected score={best[0]:.3f} hydro={best[2]:.3f} chg={best[3]:.3f} H={best[4]:.3f}", flush=True)
        else:
            print(f"{name} no sequence passed both screens", flush=True)
    header = "design\tmpnn_score\thydrophobic_frac\tcharged_frac\tentropy\tdistinct\thomopolymer\tmax_frac\tpass\tsequence\n"
    (ROOT / "MPNN_CANDIDATES.tsv").write_text(header + "".join("\t".join(r) + "\n" for r in rows))
    sel_header = "design\tmpnn_score\thydrophobic_frac\tcharged_frac\tentropy\tsequence\n"
    (ROOT / "MPNN_SELECTED.tsv").write_text(
        sel_header + "".join(f"{n}\t{b[0]:.4f}\t{b[2]:.3f}\t{b[3]:.3f}\t{b[4]:.3f}\t{b[1]}\n" for n, b in selected))
    print(f"selected {len(selected)} / {sum(1 for p in pdbs if p.stem not in SKIP)}", flush=True)

if __name__ == "__main__":
    main()

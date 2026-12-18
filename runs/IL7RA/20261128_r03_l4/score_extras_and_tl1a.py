#!/usr/bin/env python3
"""Score four more IL-7Ra alternates and the geometry-ok TL1A r02 backbones."""
import json, math, os, re, subprocess, sys
from collections import Counter
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
R03 = ROOT / "runs/IL7RA/20261128_r03_l4"
R02 = ROOT / "runs/TL1A/20261128_r02"
PY = "/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/modern-reuse-env/bin/python"
MPNN = "/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/ProteinMPNN/protein_mpnn_run.py"
HYDRO, CHARGED = set("AILMFVWY"), set("DEKR")
os.environ["OF3_BACKEND"] = "legacy"
os.environ["OF3_API_URL"] = "http://192.168.1.39:8000"
sys.path.insert(0, "/pyg-vepfs/public/qlw/openfold3")
from of3_cli.complex import ComplexClient

CLIENT = ComplexClient(url="http://192.168.1.39:8000")
IL7_REC = (
    "ESGYAQNGDLEDAELDDYSFSCYSQLEVNGSQHSLTCAFEDPDVNITNLEFEICGALVEVKCLNFRKLQEIYFIETKKFLLIGKSNICVKVGEKSLTCKKIDLTTIVKPEAPFDLSVVYREGANDFVVTFNTSHLQKKYVKVLMHDVAYRQEKDENKWTHVNLSSTKLTLLQRKLQPAAMYEIKVRSIPDHYFKGFWSEWSPSYYFRTPEINNSSGEMD"
)
TL1A_REC = "".join(
    l.strip() for l in (ROOT / "targets/TL1A/official_human.fasta").read_text().splitlines() if not l.startswith(">")
)
TL1A_MSA = ROOT / "runs/TL1A/of3-diversity-v13-mpnn-confirm-20261118/target.a3m"
IL7_MSA = R03 / "g1/target.a3m"

def stats(seq):
    n = len(seq)
    c = Counter(seq)
    hydro = sum(c[a] for a in HYDRO) / n
    chg = sum(c[a] for a in CHARGED) / n
    ent = -sum((v / n) * math.log2(v / n) for v in c.values())
    run = longest = 1
    for i in range(1, n):
        run = run + 1 if seq[i] == seq[i - 1] else 1
        longest = max(longest, run)
    return hydro, chg, ent, len(c), longest, max(c.values()) / n

def screen_ok(seq):
    hydro, chg, ent, distinct, homo, frac = stats(seq)
    return (hydro >= 0.39 and chg <= 0.49 and ent >= 3.06 and distinct >= 13
            and homo <= 3 and frac <= 0.29)

def ident(a, b):
    return sum(x == y for x, y in zip(a, b)) / len(a)

def score_one(name, chains, out_dir):
    body = {"schema_version": "1.0", "name": name, "chains": chains, "seeds": [101], "num_samples": 1}
    print(f"submit {name}", flush=True)
    job_id = CLIENT.submit(body)["job_id"]
    status = CLIENT.wait(job_id, timeout=3600, poll_secs=10)
    if status.get("status") != "completed":
        print(f"{name} {status.get('status')}", flush=True)
        return job_id, None, None
    downloaded = CLIENT.download(job_id, out_dir)
    sample = downloaded["samples"][0]
    base = Path(downloaded["output_dir"])
    agg = json.loads((base / sample["summary"]).read_text())
    conf = json.loads((base / sample["confidence"]).read_text())
    mapping = json.loads((base / sample["mapping"]).read_text())
    chains_tok = [tok["chain_id"] for tok in mapping["tokens"]]
    pae = conf["pae"]
    pae_min = min(pae[i][j] for i, ci in enumerate(chains_tok) for j, cj in enumerate(chains_tok) if ci != cj)
    print(f"{name} iptm={agg['iptm']:.4f} pae_min={pae_min:.2f}", flush=True)
    return job_id, float(agg["iptm"]), float(pae_min)

def il7_chains(seq):
    return [
        {"chain_id": "A", "role": "target", "sequence": IL7_REC, "msa_mode": "precomputed", "msa_a3m": IL7_MSA.read_text()},
        {"chain_id": "B", "role": "binder", "sequence": seq, "msa_mode": "single_sequence"},
    ]

def pick_extras():
    chosen = []
    for line in (ROOT / "submissions/IL7RA/20261128_v15/sequences.csv").read_text().splitlines()[1:]:
        seq = line.split(",", 1)[1].strip()
        if len(seq) == 85:
            chosen.append(seq)
    pool = []
    for line in (R03 / "MPNN_CANDIDATES.tsv").read_text().splitlines()[1:]:
        design, score, *rest, ok, seq = line.rstrip("\n").split("\t")
        # columns: design score hydro chg ent distinct homo frac pass seq
        parts = line.rstrip("\n").split("\t")
        design, score, ok, seq = parts[0], float(parts[1]), parts[8], parts[9]
        if ok != "yes" or seq in chosen:
            continue
        if any(ident(seq, c) >= 0.70 for c in chosen):
            continue
        pool.append((score, design, seq))
    pool.sort()
    picked, used = [], set()
    for score, design, seq in pool:
        if design in used:
            continue
        if any(ident(seq, s) >= 0.70 for _, _, s in picked) or any(ident(seq, c) >= 0.70 for c in chosen):
            continue
        picked.append((score, design, seq))
        used.add(design)
        if len(picked) == 4:
            break
    return picked

def mpnn(pdb, chain, dest, n=8):
    fa = dest / "seqs" / f"{pdb.stem}.fa"
    if not fa.exists():
        dest.mkdir(parents=True, exist_ok=True)
        cmd = [PY, "-u", MPNN, "--pdb_path", str(pdb), "--pdb_path_chains", chain,
               "--out_folder", str(dest), "--num_seq_per_target", str(n),
               "--sampling_temp", "0.15 0.25", "--batch_size", "1",
               "--use_soluble_model", "--model_name", "v_48_020", "--omit_AAs", "C", "--seed", "9405"]
        env = dict(os.environ, CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="4")
        with (dest / "mpnn.log").open("w") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True, env=env)
    best = None
    for meta, seq in zip(fa.read_text().splitlines()[2::2], fa.read_text().splitlines()[3::2]):
        seq = seq.strip().split("/")[-1]
        if not screen_ok(seq):
            continue
        score = float(re.search(r"(?<!global_)score=([0-9.]+)", meta).group(1))
        if best is None or score < best[0]:
            best = (score, seq)
    return best

def main():
    extra_rows = []
    for score, design, seq in pick_extras():
        job, iptm, pae = score_one(f"IL7RA_r03_{design}_alt", il7_chains(seq), R03 / "g1_alt/results")
        ok = iptm is not None and iptm >= 0.40
        extra_rows.append((design, f"{score:.3f}", seq, job, "" if iptm is None else f"{iptm:.4f}",
                           "" if pae is None else f"{pae:.2f}", "yes" if ok else "no"))
        print(f"alt {design} pass={ok}", flush=True)
    (R03 / "G1_ALT_RESULTS.tsv").write_text(
        "design\tmpnn_score\tsequence\tjob_id\tiptm\tpae_min\tg1_pass\n"
        + "".join("\t".join(r) + "\n" for r in extra_rows))

    # TL1A geometry-ok under the relaxed gate, from the earlier CPU screen.
    keep = {"arm1_d_0", "arm1_d_1", "arm1_d_2", "arm1_d_4", "arm1_d_5", "arm1_d_9",
            "arm1_d_11", "arm1_d_12", "arm1_d_13", "arm1_d_14", "arm1_d_15"}
    tl_rows = []
    msa = TL1A_MSA.read_text()
    for pdb in sorted(R02.glob("arm1_d_*.pdb"), key=lambda p: int(p.stem.split("_")[-1])):
        if pdb.stem not in keep:
            continue
        best = mpnn(pdb, "D", R02 / "mpnn" / pdb.stem)
        if best is None:
            print(f"{pdb.stem} no screened sequence", flush=True)
            tl_rows.append((pdb.stem, "", "", "", "", "", "no"))
            continue
        score, seq = best
        chains = [
            {"chain_id": "A", "role": "target", "sequence": TL1A_REC, "msa_mode": "precomputed", "msa_a3m": msa},
            {"chain_id": "B", "role": "target", "sequence": TL1A_REC, "msa_mode": "precomputed", "msa_a3m": msa},
            {"chain_id": "C", "role": "target", "sequence": TL1A_REC, "msa_mode": "precomputed", "msa_a3m": msa},
            {"chain_id": "D", "role": "binder", "sequence": seq, "msa_mode": "single_sequence"},
        ]
        job, iptm, pae = score_one(f"TL1A_r02_{pdb.stem}", chains, R02 / "g1/results")
        ok = iptm is not None and iptm >= 0.25
        tl_rows.append((pdb.stem, f"{score:.3f}", seq, job, "" if iptm is None else f"{iptm:.4f}",
                        "" if pae is None else f"{pae:.2f}", "yes" if ok else "no"))
        (R02 / "G1_RESULTS.tsv").write_text(
            "design\tmpnn_score\tsequence\tjob_id\tiptm\tpae_min\tg1_pass\n"
            + "".join("\t".join(r) + "\n" for r in tl_rows))
    print(f"IL7 extras pass {sum(r[-1]=='yes' for r in extra_rows)} / {len(extra_rows)}", flush=True)
    print(f"TL1A pass {sum(r[-1]=='yes' for r in tl_rows)} / {len(tl_rows)}", flush=True)

if __name__ == "__main__":
    main()

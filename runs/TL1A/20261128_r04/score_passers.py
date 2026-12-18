#!/usr/bin/env python3
"""Sequence-design and score geometry-passing r04 TL1A backbones."""
import os, re, subprocess, sys
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
R04 = ROOT / "runs/TL1A/20261128_r04"
PY = "/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/modern-reuse-env/bin/python"
MPNN = "/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/ProteinMPNN/protein_mpnn_run.py"
sys.path.insert(0, str(R04.parent.parent.parent / "runs/IL7RA/20261128_r03_l4"))
# reuse the scorer helpers by importing the previous module's functions via runpy-free copy
os.environ["OF3_BACKEND"] = "legacy"
os.environ["OF3_API_URL"] = "http://192.168.1.39:8000"
sys.path.insert(0, "/pyg-vepfs/public/qlw/openfold3")
from of3_cli.complex import ComplexClient
import importlib.util
spec = importlib.util.spec_from_file_location(
    "score_extras",
    ROOT / "runs/IL7RA/20261128_r03_l4/score_extras_and_tl1a.py",
)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

KEEP = Path("/tmp/tl1a_r04_keep.txt").read_text().split()
CLIENT = ComplexClient(url="http://192.168.1.39:8000")
TL1A_REC = mod.TL1A_REC
MSA = mod.TL1A_MSA.read_text()
rows = []
for stem in KEEP:
    pdb = R04 / f"{stem}.pdb"
    best = mod.mpnn(pdb, "D", R04 / "mpnn" / stem)
    if best is None:
        print(f"{stem} no screened sequence", flush=True)
        rows.append((stem, "", "", "", "", "", "no"))
        continue
    score, seq = best
    chains = [
        {"chain_id": "A", "role": "target", "sequence": TL1A_REC, "msa_mode": "precomputed", "msa_a3m": MSA},
        {"chain_id": "B", "role": "target", "sequence": TL1A_REC, "msa_mode": "precomputed", "msa_a3m": MSA},
        {"chain_id": "C", "role": "target", "sequence": TL1A_REC, "msa_mode": "precomputed", "msa_a3m": MSA},
        {"chain_id": "D", "role": "binder", "sequence": seq, "msa_mode": "single_sequence"},
    ]
    print(f"submit {stem}", flush=True)
    job = CLIENT.submit({"schema_version": "1.0", "name": f"TL1A_r04_{stem}", "chains": chains, "seeds": [101], "num_samples": 1})["job_id"]
    status = CLIENT.wait(job, timeout=3600, poll_secs=10)
    if status.get("status") != "completed":
        print(f"{stem} {status.get('status')}", flush=True)
        rows.append((stem, f"{score:.3f}", seq, job, "", "", "no"))
        continue
    downloaded = CLIENT.download(job, R04 / "g1/results")
    sample = downloaded["samples"][0]
    base = Path(downloaded["output_dir"])
    import json
    agg = json.loads((base / sample["summary"]).read_text())
    conf = json.loads((base / sample["confidence"]).read_text())
    mapping = json.loads((base / sample["mapping"]).read_text())
    toks = [t["chain_id"] for t in mapping["tokens"]]
    pae = conf["pae"]
    pae_min = min(pae[i][j] for i, ci in enumerate(toks) for j, cj in enumerate(toks) if ci != cj)
    iptm = float(agg["iptm"])
    ok = "yes" if iptm >= 0.25 else "no"
    print(f"{stem} iptm={iptm:.4f} pae_min={pae_min:.2f} {ok}", flush=True)
    rows.append((stem, f"{score:.3f}", seq, job, f"{iptm:.4f}", f"{pae_min:.2f}", ok))
    (R04 / "G1_RESULTS.tsv").write_text(
        "design\tmpnn_score\tsequence\tjob_id\tiptm\tpae_min\tg1_pass\n"
        + "".join("\t".join(r) + "\n" for r in rows))
print(f"pass {sum(r[-1]=='yes' for r in rows)} / {len(rows)}", flush=True)

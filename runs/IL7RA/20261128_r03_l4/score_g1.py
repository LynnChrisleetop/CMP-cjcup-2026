#!/usr/bin/env python3
"""Submit one in-band sequence per G0-passing backbone to the private OF3 service."""
import json, os, sys
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/IL7RA/20261128_r03_l4")
G1 = ROOT / "g1"
G1.mkdir(exist_ok=True)
MSA_SRC = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/IL7RA/20261128_r01/g1_batch/target.a3m")
MSA = G1 / "target.a3m"
if not MSA.exists():
    MSA.symlink_to(MSA_SRC)

RECEPTOR = (
    "ESGYAQNGDLEDAELDDYSFSCYSQLEVNGSQHSLTCAFEDPDVNITNLEFEICGALVEVKCLNFRKLQEIYFIETKKFLLIGKSNICVKVGEKSLTCKKIDLTTIVKPEAPFDLSVVYREGANDFVVTFNTSHLQKKYVKVLMHDVAYRQEKDENKWTHVNLSSTKLTLLQRKLQPAAMYEIKVRSIPDHYFKGFWSEWSPSYYFRTPEINNSSGEMD"
)
os.environ["OF3_BACKEND"] = "legacy"
os.environ["OF3_API_URL"] = "http://192.168.1.39:8000"
sys.path.insert(0, "/pyg-vepfs/public/qlw/openfold3")
from of3_cli.complex import ComplexClient

client = ComplexClient(url="http://192.168.1.39:8000")
selected = []
for line in (ROOT / "MPNN_SELECTED.tsv").read_text().splitlines()[1:]:
    design, score, hydro, chg, ent, seq = line.split("\t")
    selected.append((design, seq, score, hydro, chg, ent))

rows = []
for design, seq, score, hydro, chg, ent in selected:
    body = {
        "schema_version": "1.0",
        "name": f"IL7RA_r03_{design}",
        "chains": [
            {"chain_id": "A", "role": "target", "sequence": RECEPTOR, "msa_mode": "precomputed", "msa_a3m": MSA.read_text()},
            {"chain_id": "B", "role": "binder", "sequence": seq, "msa_mode": "single_sequence"},
        ],
        "seeds": [101],
        "num_samples": 1,
    }
    print(f"submit {design}", flush=True)
    submitted = client.submit(body)
    job_id = submitted["job_id"]
    (G1 / f"{design}_submission.json").write_text(json.dumps({"job_id": job_id, "design": design}))
    status = client.wait(job_id, timeout=3600, poll_secs=10)
    if status.get("status") != "completed":
        print(f"{design} {status.get('status')} {status.get('error_message')}", flush=True)
        rows.append((design, job_id, "", "", score, hydro, chg, "no"))
        continue
    downloaded = client.download(job_id, G1 / "results")
    sample = downloaded["samples"][0]
    agg_path = Path(downloaded["output_dir"]) / sample["summary"]
    agg = json.loads(agg_path.read_text())
    iptm = float(agg["iptm"])
    conf = json.loads((Path(downloaded["output_dir"]) / sample["confidence"]).read_text())
    mapping = json.loads((Path(downloaded["output_dir"]) / sample["mapping"]).read_text())
    chains = [tok["chain_id"] for tok in mapping["tokens"]]
    pae = conf["pae"]
    pae_min = min(pae[i][j] for i, ci in enumerate(chains) for j, cj in enumerate(chains) if ci != cj)
    ok = "yes" if iptm >= 0.5 else "no"
    rows.append((design, job_id, f"{iptm:.4f}", f"{pae_min:.2f}", score, hydro, chg, ok))
    print(f"{design} iptm={iptm:.4f} pae_min={pae_min:.2f} {ok}", flush=True)
    out = ROOT / "G1_RESULTS.tsv"
    header = "design\tjob_id\tiptm\tpae_min\tmpnn_score\thydrophobic_frac\tcharged_frac\tg1_pass\n"
    out.write_text(header + "".join("\t".join(r) + "\n" for r in rows))

print(f"G1 pass {sum(r[-1]=='yes' for r in rows)} / {len(rows)}", flush=True)

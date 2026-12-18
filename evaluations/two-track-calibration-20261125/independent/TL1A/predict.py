
import hashlib
import json
import os
import random
import subprocess
import sys
import traceback
from pathlib import Path

import numpy as np
import torch
from Bio import SeqIO
from Bio.PDB import MMCIFParser, PDBIO
from Bio.SeqUtils import seq1
from esm.models.esmfold2 import ESMFold2InputBuilder, EsmFold2Model, MSA, ProteinInput, StructurePredictionInput

root = Path(__file__).resolve().parent
inputs = root / "inputs"
output = root / ("seed"+os.environ["ESM_SEED"])
output.mkdir(exist_ok=True)
weights = Path(sys.argv[1])
status_path = root / os.environ.get("ESM_STATUS_FILE", "inference-status.json")
seed = int(os.environ["ESM_SEED"])
profile_name = os.environ.get("ESM_BRIDGE_PROFILE", "paper_schedule")
bridge = json.loads(Path(os.environ["ESM_BRIDGE_MANIFEST"]).read_text())
profile = bridge["profiles"][profile_name]
loops = profile["loops"]
steps = profile["schedule_entries"]
cap = bridge["sampler"]["max_inference_sigma"]
trace = {}

def status(stage, **fields):
    temp = status_path.with_suffix(".tmp")
    temp.write_text(json.dumps(dict(stage=stage, **fields), indent=2))
    temp.replace(status_path)
    print(stage, fields, flush=True)

def parse_a3m(f):
    return list(SeqIO.parse(f, "fasta"))

try:
    target = str(SeqIO.read(inputs / "target.fasta", "fasta").seq)
    seqs = json.loads((inputs / "sequences.json").read_text())
    msa_path = inputs / "target.a3m"
    digest = hashlib.sha256(msa_path.read_bytes()).hexdigest()
    assert digest == "5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0"
    rows = parse_a3m(msa_path)
    assert len(rows) == 1024 and str(rows[0].seq) == target and len(target) == 180
    msa = MSA.from_a3m(msa_path, remove_insertions=True)
    print("torch", torch.__version__, "GPU", torch.cuda.get_device_name(), flush=True)
    builder = ESMFold2InputBuilder(ccd_cache=weights)
    subset = set(sys.argv[2:]) or set(seqs)
    assert subset <= set(seqs)
    specs = {}
    for name, seq in seqs.items():
        if name not in subset:
            continue
        spec = StructurePredictionInput(sequences=[
            ProteinInput(id="A", sequence=target, msa=msa),
            ProteinInput(id="B", sequence=target, msa=msa),
            ProteinInput(id="C", sequence=target, msa=msa),
            ProteinInput(id="D", sequence=seq),
        ])
        features, chains = builder.prepare_input(spec, seed=seed, device="cpu")
        audit_chain_order = [(x.chain_id, len(x.tokens)) for x in chains]
        assert audit_chain_order == [("A", 180), ("B", 180), ("C", 180), ("D", len(seq))]
        assert [x.token_index for c in chains for x in c.tokens] == list(range(540+len(seq)))
        a = features["msa"].reshape(-1, 540+len(seq))
        assert a.shape[0] >= 1024
        binder = a[:, 540:]
        assert len(torch.unique(binder[1:], dim=0)) == 1
        assert len(torch.unique(binder[1])) == 1
        assert not torch.equal(binder[1], binder[0])
        specs[name] = spec
    del features
    status("loading_model", inputs=len(specs))
    model = EsmFold2Model.from_pretrained(weights, device="cuda", esmc_precision="bf16").eval()
    assert model.msa_encoder is not None
    model.set_chunk_size(32)
    schedule = model.structure_head.inference_noise_schedule
    def trace_schedule(entries=None, device=None):
        values = schedule(entries, device)
        if entries == steps:
            kept = values[values <= cap]
            trace.update(schedule_entries=entries, executed_steps=len(kept), sigma_cap=cap,
                         untruncated_first_sigma=float(values[0]), kept_first_sigma=float(kept[0]))
            assert trace["executed_steps"] == profile["executed_steps"], trace
        return values
    model.structure_head.inference_noise_schedule = trace_schedule
    for name, spec in specs.items():
        dest = output / name
        dest.mkdir(exist_ok=True)
        if (dest / "result.json").exists():
            continue
        status("predicting", candidate=name)
        random.seed(seed)
        np.random.seed(seed)
        torch.manual_seed(seed)
        torch.cuda.reset_peak_memory_stats()
        trace.clear()
        result = builder.fold(model, spec, num_loops=loops, num_sampling_steps=steps,
                              num_diffusion_samples=1, seed=seed, max_inference_sigma=cap, msa_max_depth=1024,
                              complex_id=name)
        assert trace and trace["executed_steps"] == profile["executed_steps"], trace
        (dest / "schedule-trace.json").write_text(json.dumps(trace, indent=2))
        cif = dest / "model.cif"
        cif.write_text(result.complex.to_mmcif())
        st = MMCIFParser(QUIET=True).get_structure(name, cif)
        seqmap = {c.id: "".join(seq1(res.resname) for res in c if "CA" in res) for c in st[0]}
        assert list(seqmap) == list("ABCD")
        assert list(seqmap.values()) == [target, target, target, seqs[name]], [(c,len(v)) for c,v in seqmap.items()]
        io = PDBIO()
        io.set_structure(st)
        io.save(str(dest / "model.pdb"))
        pae = result.pae.float().numpy().squeeze()
        assert pae.shape == (540+len(seqs[name]), 540+len(seqs[name])) and np.isfinite(pae).all()
        plddt = result.plddt.float().numpy()
        if plddt.max() <= 1.01:
            plddt = plddt * 100
        np.savez_compressed(dest / "confidence-native.npz", pae_angstrom=pae, plddt=plddt)
        (dest / "confidence.json").write_text(json.dumps({"pae": pae.tolist()}))
        scores = {}
        for cutoff in (10, 15):
            result_file = dest / f"model_{cutoff}_{cutoff}.txt"
            with (dest / f"ipsae-{cutoff}.log").open("w") as log:
                subprocess.run([sys.executable, str(inputs / "ipsae-pinned.py"), str(dest / "confidence.json"),
                                str(dest / "model.pdb"), str(cutoff), str(cutoff)],
                               check=True, stdout=log, stderr=subprocess.STDOUT)
            pairs = [line.split() for line in result_file.read_text().splitlines()]
            scores[str(cutoff)] = max(float(vals[5]) for vals in pairs if len(vals)>6 and vals[4]=="max" and "D" in vals[:2])
        (dest / "result.json").write_text(json.dumps(dict(id=name, seed=seed, samples=1, loops=loops,
            sampling_steps=steps, executed_sampling_steps=trace["executed_steps"], protocol=profile_name, msa_sha256=digest, target_msa_rows=1024, binder_msa="query only",
            templates=False, ipSAE=scores, global_ipTM=result.iptm, global_pTM=result.ptm,
            precision="native trunk, BF16 ESMC", gpu=torch.cuda.get_device_name(), peak_gpu_gib=torch.cuda.max_memory_allocated()/2**30), indent=2))
    status("complete", results=len(specs))
except Exception as exc:
    status("failed", error=str(exc), traceback=traceback.format_exc())
    raise

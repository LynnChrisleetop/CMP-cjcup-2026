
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
mode = os.environ["MASK_MODE"]
assert mode in ("default","off")
output = root / f"{os.environ['MASK_STAGE']}-{os.environ['ESM_SEED']}"
output.mkdir(exist_ok=True)
weights = Path(sys.argv[1])
status_path = root / os.environ.get("ESM_STATUS_FILE", "inference-status.json")
seed = int(os.environ["ESM_SEED"])
loops = 20
steps = 200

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
    assert digest == "c4630ca68e05214c08207c09e0913d788d6e05f8a0a7a52c9d615281c004ecba"
    rows = parse_a3m(msa_path)
    assert len(rows) == 535 and str(rows[0].seq) == target and len(target) == 219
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
            ProteinInput(id="D", sequence=seq),
        ])
        features, chains = builder.prepare_input(spec, seed=seed, device="cpu")
        audit_chain_order = [(x.chain_id, len(x.tokens)) for x in chains]
        assert audit_chain_order == [("A", 219), ("D", 80)]
        assert [x.token_index for c in chains for x in c.tokens] == list(range(299))
        a = features["msa"].reshape(-1, 299)
        assert a.shape[0] >= 535
        binder = a[:, 219:]
        assert len(torch.unique(binder[1:], dim=0)) == 1
        assert len(torch.unique(binder[1])) == 1
        assert not torch.equal(binder[1], binder[0])
        specs[name] = spec
    del features
    status("loading_model", inputs=len(specs))
    model = EsmFold2Model.from_pretrained(weights, device="cuda", esmc_precision="bf16").eval()
    assert model.msa_encoder is not None
    model.set_chunk_size(32)
    import importlib
    module = importlib.import_module("esm.models.esmfold2.model")
    original_mask = module.maybe_apply_msa_column_masking
    original_sample = model.structure_head.sample
    donor = int(os.environ["MASK_DONOR"])
    stage = os.environ["MASK_STAGE"]
    diff_seed = int(os.environ["DIFF_SOURCE"])
    states = root / "states"
    states.mkdir(exist_ok=True)
    mask_dir = root / "masks"
    mask_dir.mkdir(exist_ok=True)
    mask_audit = []
    diffusion_rng = []
    def mask_with_matched_rng(mask, rate):
        assert rate == 0.1 and mask is not None
        masked = original_mask(mask, rate)
        active = mask.bool() if mode == "off" else masked
        saved=torch.load(mask_dir/"44.pt",weights_only=True)
        assert torch.equal(saved["mask"],mask.cpu())
        active=saved["masked"].to(mask.device)
        assert torch.equal(active.cpu(),saved["masked"])
        mask_digest=hashlib.sha256(active.cpu().numpy().tobytes()).hexdigest()
        assert mask_digest==json.loads((root/"historical-mask-audit.json").read_text())["full_sha256"]
        mask_audit.append(dict(sha256=mask_digest, rate=rate, effective_rate=0 if mode == "off" else rate,
                               removed=int((mask.bool() & ~active).sum().item()),
                               tokens=mask.shape[-1], rows=mask.shape[-2]))
        return active
    def sample_with_audit(*args, **kwargs):
        def digest(state):
            return hashlib.sha256(state.cpu().numpy().tobytes()).hexdigest()
        native=dict(cpu=torch.get_rng_state(),cuda=torch.cuda.get_rng_state())
        if diff_seed==seed:
            torch.save(native,states/f"{seed}.pt")
            applied=native
        else:
            applied=torch.load(states/f"{diff_seed}.pt",weights_only=True)
            torch.set_rng_state(applied["cpu"])
            torch.cuda.set_rng_state(applied["cuda"])
        z=kwargs["z_trunk"]
        trunk=hashlib.sha256(z.contiguous().view(torch.uint8).cpu().numpy().tobytes()).hexdigest()
        diffusion_rng.append(dict(native={k:digest(v) for k,v in native.items()},
                                  applied={k:digest(v) for k,v in applied.items()},trunk_sha256=trunk,
                                  diffusion_source=diff_seed))
        return original_sample(*args, **kwargs)
    module.maybe_apply_msa_column_masking = mask_with_matched_rng
    model.structure_head.sample = sample_with_audit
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
        result = builder.fold(model, spec, num_loops=loops, num_sampling_steps=steps,
                              num_diffusion_samples=1, seed=seed, msa_max_depth=535,
                              complex_id=name)
        assert len(mask_audit) == len(diffusion_rng) == 1
        assert (mask_audit[0]["removed"] == 0) == (mode == "off")
        (dest / "rng-audit.json").write_text(json.dumps(dict(mask=mask_audit[0], pre_diffusion=diffusion_rng[0]), indent=2))
        cif = dest / "model.cif"
        cif.write_text(result.complex.to_mmcif())
        st = MMCIFParser(QUIET=True).get_structure(name, cif)
        seqmap = {c.id: "".join(seq1(res.resname) for res in c if "CA" in res) for c in st[0]}
        assert list(seqmap) == list("AD")
        assert list(seqmap.values()) == [target,seqs[name]], [(c,len(v)) for c,v in seqmap.items()]
        io = PDBIO()
        io.set_structure(st)
        io.save(str(dest / "model.pdb"))
        pae = result.pae.float().numpy().squeeze()
        assert pae.shape == (299, 299) and np.isfinite(pae).all()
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
            sampling_steps=steps, msa_sha256=digest, target_msa_rows=535, binder_msa="query only",
            templates=False, ipSAE=scores, global_ipTM=result.iptm, global_pTM=result.ptm,
            precision="native trunk, BF16 ESMC", gpu=torch.cuda.get_device_name(), peak_gpu_gib=torch.cuda.max_memory_allocated()/2**30), indent=2))
    status("complete", results=len(specs))
except Exception as exc:
    status("failed", error=str(exc), traceback=traceback.format_exc())
    raise
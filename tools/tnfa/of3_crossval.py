#!/usr/bin/env python3
"""Independent cross-validation of our top designs with OpenFold3.

Why this exists
---------------
Every candidate in this project was selected *by* ESMFold2+ipSAE. Repeated
ProteinMPNN rounds pushed the best score from 0.52 to 0.85 while keeping the
interface clash-free, which is either a genuinely excellent design or repeated
fitting to one model's preferences. Local reasoning cannot separate those, because
the same metric is both the objective and the evidence.

OpenFold3 is a different model family with a different training set. If it also
sees a confident binder-target interface, that is independent support. If it sees
nothing, the progression is likely metric-fitting and must be reported as such.

Reports per design:
  iptm            OpenFold3 interface pTM for the whole complex
  interface_pae   mean PAE across the binder-target chain pair (lower is better)
  verdict         'supported' if iptm >= 0.5 and interface_pae <= 12, else 'not_supported'
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import requests

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
SVC = Path("/pyg-vepfs/public/pyg-compute-service/openfold/openfold-3-local")


def api_key() -> str:
    for line in (SVC / ".env").read_text().splitlines():
        if line.startswith("OPENFOLD3_API_KEYS="):
            return line.split("=", 1)[1].split(",")[0].strip()
    raise SystemExit("OPENFOLD3_API_KEYS not found in service .env")


def read_single_fasta(p: Path) -> str:
    chunks, started = [], False
    for line in p.read_text().splitlines():
        if line.startswith(">"):
            started = True
            continue
        if started:
            chunks.append(line.strip())
    return "".join(chunks).upper()


def submit(base: str, headers: dict, name: str, target: str, binder: str,
           target_msa: Path, binder_msa: Path) -> str:
    # OpenFold3 0.5.x takes an InferenceQuerySet: seeds plus a mapping of query name
    # to Query, and each Chain needs molecule_type + chain_ids (a list) + sequence.
    #
    # The service's own MSA search is not usable here (its local uniref30 lookup exits
    # non-zero), so both chains get precomputed alignments. That also matches the
    # competition protocol more closely: the target carries a real MSA while the
    # designed chain is effectively single-sequence.
    body = {
        "query": {
            "seeds": [101],
            "queries": {
                name: {
                    "chains": [
                        {"molecule_type": "PROTEIN", "chain_ids": ["A"], "sequence": target,
                         "main_msa_file_paths": [str(target_msa.resolve())]},
                        {"molecule_type": "PROTEIN", "chain_ids": ["B"], "sequence": binder,
                         "main_msa_file_paths": [str(binder_msa.resolve())]},
                    ],
                    "use_msas": True,
                    # paired-MSA search needs colabfold_envdb, which is unavailable on
                    # this deployment; the main alignments supplied above are enough
                    "use_paired_msas": False,
                    "use_main_msas": True,
                }
            },
        },
        "options": {"use_templates": False},
    }
    r = requests.post(f"{base}/api/v1/jobs", json=body, headers=headers, timeout=120)
    if r.status_code not in (200, 201):
        raise SystemExit(f"submit failed {r.status_code}: {r.text[:500]}")
    return r.json().get("job_id") or r.json().get("id")


def wait(base: str, headers: dict, job_id: str, timeout_s: int = 3600) -> dict:
    t0 = time.time()
    while time.time() - t0 < timeout_s:
        r = requests.get(f"{base}/api/v1/jobs/{job_id}", headers=headers, timeout=60)
        if r.status_code == 200:
            d = r.json()
            st = (d.get("status") or "").lower()
            if st in ("completed", "succeeded", "success"):
                return d
            if st in ("failed", "error", "cancelled"):
                return d
        time.sleep(20)
    return {"status": "timeout"}


def fetch_outputs(base: str, headers: dict, job_id: str) -> list[str]:
    r = requests.get(f"{base}/api/v1/jobs/{job_id}/outputs", headers=headers, timeout=60)
    if r.status_code != 200:
        return []
    d = r.json()
    if isinstance(d, dict):
        for key in ("files", "outputs", "items"):
            if key in d and isinstance(d[k], list):
                return [f if isinstance(f, str) else f.get("path") or f.get("name") for f in d[key]]
    return []


def get_file(base: str, headers: dict, job_id: str, path: str) -> bytes | None:
    r = requests.get(f"{base}/api/v1/jobs/{job_id}/outputs/{path}", headers=headers, timeout=120)
    return r.content if r.status_code == 200 else None


def chain_pair_pae(conf: dict, mapping: dict | None) -> float | None:
    """Mean PAE between binder (B) and target (A) residues, both directions."""
    pae = conf.get("pae")
    if not pae:
        return None
    arr = np.array(pae, dtype=float)
    if arr.ndim != 2:
        return None
    # without a chain map, fall back to the asymmetric half of the matrix
    if mapping and "chain_lengths" in mapping:
        lens = mapping["chain_lengths"]
        a, b = lens.get("A"), lens.get("B")
        if a and b and arr.shape[0] == a + b:
            ab = arr[:a, a:a + b]
            ba = arr[a:a + b, :a]
            return float((ab.mean() + ba.mean()) / 2)
    n = arr.shape[0]
    return float((arr[: n // 2, n // 2:].mean() + arr[n // 2:, : n // 2].mean()) / 2)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--binders", type=Path, required=True, help="JSON name -> sequence")
    ap.add_argument("--target-fasta", type=Path,
                    default=ROOT / "targets/TNFA/official_human.fasta")
    ap.add_argument("--base", default="http://127.0.0.1:8000")
    ap.add_argument("--out", type=Path, default=ROOT / "evaluations/TNFA/of3_crossval.json")
    ap.add_argument("--timeout", type=int, default=3600)
    ap.add_argument("--target-msa", type=Path,
                    default=ROOT / "runs/TNFA/msa-20261128/target_clean.a3m")
    args = ap.parse_args()

    headers = {"X-API-Key": api_key()}
    target = read_single_fasta(args.target_fasta)
    binders = json.loads(args.binders.read_text())
    print(f"target {len(target)} aa; {len(binders)} binders to validate")
    if not args.target_msa.exists():
        raise SystemExit(f"target MSA missing: {args.target_msa}")
    print(f"target MSA: {args.target_msa.name}")
    msa_dir = ROOT / "runs/TNFA/affinity/of3_msa"
    msa_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for i, (name, seq) in enumerate(binders.items(), 1):
        print(f"\n[{i}/{len(binders)}] {name} ({len(seq)} aa)")
        # single-sequence alignment for the designed chain, so it carries no
        # evolutionary information from other antibodies
        bmsa = msa_dir / f"{name}.a3m"
        bmsa.write_text(f">{name}\n{seq}\n")
        try:
            job = submit(args.base, headers, name, target, seq, args.target_msa, bmsa)
        except SystemExit as exc:
            print(f"  {exc}")
            rows.append({"id": name, "error": str(exc)})
            continue
        print(f"  job {job}")
        st = wait(args.base, headers, job, args.timeout)
        status = (st.get("status") or "").lower()
        print(f"  status: {status}")
        if status not in ("completed", "succeeded", "success"):
            rows.append({"id": name, "job_id": job, "status": status})
            continue

        files = fetch_outputs(args.base, headers, job)
        conf_name = next((f for f in files if f.endswith("_confidences.json")), None)
        map_name = next((f for f in files if f.endswith("_mapping.json")), None)
        model_name = next((f for f in files if f.endswith("_model.cif")), None)

        conf, mapping = {}, None
        if conf_name:
            raw = get_file(args.base, headers, job, conf_name)
            if raw:
                conf = json.loads(raw)
        if map_name:
            raw = get_file(args.base, headers, job, map_name)
            if raw:
                mapping = json.loads(raw)

        iptm = conf.get("iptm")
        pae = chain_pair_pae(conf, mapping)
        verdict = ("supported" if (iptm is not None and pae is not None
                                   and iptm >= 0.5 and pae <= 12) else "not_supported")
        rows.append({"id": name, "job_id": job, "status": status, "iptm": iptm,
                     "interface_pae": None if pae is None else round(pae, 2),
                     "ptm": conf.get("ptm"), "verdict": verdict,
                     "model_cif": model_name})
        print(f"  iptm={iptm} interface_pae={None if pae is None else round(pae,2)} -> {verdict}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({
        "method": "OpenFold3 local service, same binder-target pair, target MSA generated "
                  "by the service (uniref30), binder as single sequence",
        "not_a_competition_score": True,
        "rows": rows}, indent=2) + "\n")
    print(f"\nwrote {args.out}")

    ok = [r for r in rows if r.get("verdict") == "supported"]
    print(f"supported by OpenFold3: {len(ok)}/{len(rows)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

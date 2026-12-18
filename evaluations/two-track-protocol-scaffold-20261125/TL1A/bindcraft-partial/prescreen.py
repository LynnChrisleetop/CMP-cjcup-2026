from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys

from Bio.SeqUtils import seq1

HERE = Path(__file__).resolve().parent
GENERATOR = HERE.parent / "bindcraft"
sys.path.insert(0, str(GENERATOR))
import screen_native as s

NATIVE = GENERATOR / "native-trajectory.json"
PARTIAL = GENERATOR / "raw/tl_bc69_6901.design_logits.partial.pdb"
NOVELTY_DIR = HERE.parents[2] / "two-track-calibration-20261125/novelty"
NOVELTY_NAME = "protocol-scaffold-TL1A-bindcraft-partial"
ID = "tl_bc69_6901_logits_diagnostic"


def dump(path, contents):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(contents, indent=2, allow_nan=False) + "\n")
    temp.replace(path)


def gate():
    assert (GENERATOR / "GENERATION_COMPLETE").is_file()
    s.HERE = HERE
    m = s.PDB.get_structure("stage1", PARTIAL)[0]
    b = m["B"]
    seq = "".join(seq1(r.resname) for r in b)
    assert len(b) == len(seq) == 80 and [r.id[1] for r in b] == list(range(1, 81))
    assert set(seq) <= set("ACDEFGHIKLMNPQRSTVWY")
    assert all(a in r for r in b for a in ("N", "CA", "C", "O"))
    row = {
        "id": ID, "parent": "tl_prospective_fixed_2", "backbone": ID,
        "sequence": seq, "sequence_sha256": sha256(seq.encode()).hexdigest(),
        "source": str(PARTIAL), "binder_chain": "B", "own_design": True,
        "raw_source": str(PARTIAL), "stage": "incomplete_native_bindcraft_logits_intermediate",
        "role": "diagnostic_only_no_nomination_no_holdout",
        "raw_source_sha256": sha256(PARTIAL.read_bytes()).hexdigest(),
        "exported_discrete_sequence_basis": "The 80 canonical PDB residue names resolve the coordinate export atom types; underlying optimization was soft logits, was not hard one-hot final.",
    }
    s0, path, geometry = s.normalize(row)
    row.update(source=str(path), source_model=str(path), binder_chain="D",
               target_output_to_canonical=dict(zip("ABC", "ABC")), geometry=geometry)
    reasons = s.matched_gate(geometry)
    if seq in s.known:
        reasons.append("known_sequence")
    if "C" in seq or re.search(r"N[^P][ST]", seq):
        reasons.append("sequence_prefilter")
    refs = s.historical_families()
    refs.update({ref["id"]: s.ca_coordinates(s.PDB.get_structure(ref["id"], ref["source"])[0][ref.get("binder_chain", "D")])
                 for ref in json.loads((HERE.parent / "rfd3/ledger-proposals.json").read_text())})
    d = s.ca_coordinates(s0["D"])
    similarity = {k: s.compare_family(d, ref) for k, ref in refs.items()}
    if any(s.same_structural_family(x) for x in similarity.values()):
        reasons.append("represented_CA_family")
    row.update(family_alignments=similarity, geometry_pass=not s.matched_gate(geometry), rejection_reasons=reasons)
    if not reasons:
        query = HERE / "novelty-input.fasta"
        query.write_text(f">{ID}\n{seq}\n")
        report = NOVELTY_DIR / "preflights" / (NOVELTY_NAME + ".json")
        if not report.is_file():
            with (HERE / "novelty.log").open("w") as log:
                subprocess.run([sys.executable, str(NOVELTY_DIR / "preflight_candidates.py"),
                                "--track", "TL1A", "--input", str(query), "--output-name", NOVELTY_NAME],
                               stdout=log, stderr=subprocess.STDOUT, check=True)
        latest = json.loads(report.read_text())
        assert latest["uploaded"] is False and latest["submitted"] is False
        novel = latest["candidates"][0]["decision"]
        row.update(novelty_result=novel, novelty_source=str(report), official_novelty="unverified")
        if novel != "no_conflict_with_available_local_refs":
            reasons.append("local_novelty_preflight")
    dump(HERE / "ledger-proposals.json", [row])
    dump(HERE / "panel.json", [] if reasons else [row])
    dump(HERE / "prescreen.json", {k: v for k, v in row.items() if k != "sequence"})
    print({k: row.get(k) for k in ("id", "geometry_pass", "rejection_reasons", "novelty_result", "family_alignments")})


if __name__ == "__main__":
    gate()


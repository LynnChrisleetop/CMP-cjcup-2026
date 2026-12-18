"""Confirm audit-to-current-draft traceability without changing either draft."""
import csv
import hashlib
import json
from pathlib import Path


root = Path(__file__).resolve().parent
project = root.parents[2]
audit = root / "novelty-summary.tsv"
digest = hashlib.sha256(audit.read_bytes()).hexdigest()
with audit.open(newline="") as source:
    audited = {(r["track"],r["candidate"]):r for r in csv.DictReader(source, delimiter="\t")}
reports = {}
for track, expected in (("TL1A",4),("IL7RA",7)):
    folder = project/"submissions"/track/"20261125_v07"
    preflight = json.loads((folder/"FINAL_PREFLIGHT.json").read_text())
    assert preflight["rows"] == expected and not preflight["uploaded"] and not preflight["submitted"]
    assert preflight["audit_sha256"] == digest
    assert project/preflight["local_novelty_audit"] == audit
    with (folder/"sequences.csv").open(newline="") as file:
        retained = {r["name"]:r["sequence"] for r in csv.DictReader(file)}
    with (folder/"NOVELTY_PREFLIGHT.tsv").open(newline="") as file:
        local_audit = {r["candidate"]:r for r in csv.DictReader(file,delimiter="\t")}
    reserve = set(preflight["removed_to_internal_reserve"])
    assert len(retained)==expected and not set(retained) & reserve
    assert set(local_audit)==set(retained) | reserve
    for name in reserve:
        assert local_audit[name]==audited[(track,name)]
        assert local_audit[name]["decision"]=="candidate_conflict_review"
    assert len((folder/"design_summary.md").read_text())==preflight["summary_chars"]
    for name,seq in retained.items():
        assert local_audit[name]==audited[(track,name)]
        assert local_audit[name]["decision"]=="no_conflict_with_available_local_refs"
        assert local_audit[name]["sequence_sha256"]==hashlib.sha256(seq.encode()).hexdigest()
    for line in (folder/"SHA256SUMS").read_text().splitlines():
        value,name = line.split(None,1)
        path = folder/name.lstrip(" *")
        assert hashlib.sha256(path.read_bytes()).hexdigest()==value, name
    reports[track] = dict(rows=expected, retained_ids=sorted(retained),
                          removed_to_internal_reserve=preflight["removed_to_internal_reserve"],
                          audit_sha256=digest, draft_sha256=hashlib.sha256((folder/"sequences.csv").read_bytes()).hexdigest(),
                          official_novelty=preflight["official_novelty"], uploaded=False, submitted=False)
(root/"v07-verification.json").write_text(json.dumps(reports,indent=2)+"\n")
print(json.dumps(reports))

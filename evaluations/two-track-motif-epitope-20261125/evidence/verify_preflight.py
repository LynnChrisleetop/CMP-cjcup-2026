"""Verify retained draft and cached candidate preflight evidence without changing drafts."""
import csv
import hashlib
import json
import re
import subprocess
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CAL = ROOT / "evaluations/two-track-calibration-20261125"
NOV = CAL / "novelty"
PROTEIN = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]{40,100}")
DRAFTS = {"TL1A":"20261125_v07","IL7RA":"20261125_v08"}

def table(path, delim="\t"):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delim))

def sha(p):
    with p.open("rb") as st:
        return hashlib.file_digest(st, "sha256").hexdigest()

def digest(seq):
    return hashlib.sha256(seq.encode()).hexdigest()

def check_manifest(folder, name):
    p = folder / name
    subprocess.run(["sha256sum","--quiet","-c",name],check=True,cwd=folder,capture_output=True)
    return dict(path=str(p.relative_to(ROOT)),sha256=sha(p))

def main():
    rec = check_manifest(NOV,"SHA256SUMS")
    pre = check_manifest(NOV,"REUSABLE-PREFLIGHT-SHA256SUMS")
    reg = {r["candidate_id"]:r for r in table(ROOT/"registry/candidates.tsv")}
    audit = []
    for t, version in DRAFTS.items():
        p = ROOT / "submissions" / t / version
        manifest = check_manifest(p,"SHA256SUMS")
        seq = table(p/"sequences.csv",",")
        mapping = table(p/"candidate_mapping.tsv")
        assert len(seq)==len(mapping) and 1<=len(seq)<=20
        assert {r["name"] for r in mapping}=={r["name"] for r in seq}
        assert len({r["name"] for r in seq})==len(seq)
        assert all(PROTEIN.fullmatch(r["sequence"]) for r in seq)
        assert len({r["sequence"] for r in seq})==len(seq)
        original = {r["candidate"]:r for r in table(p/"NOVELTY_PREFLIGHT.tsv")}
        overlay = p/"NEW_CANDIDATE_NOVELTY.json"
        if overlay.exists():
            addendum=json.loads(overlay.read_text())
            assert addendum["official_novelty"]=="unverified"
            assert addendum["pinned_reference_manifest_sha256"]==sha(NOV/"novelty-audit.json")
            former_draft=ROOT/"submissions"/t/addendum["draft"]/"sequences.csv"
            assert sha(former_draft)==addendum["retained_draft_sha256"]
            original.update({r["candidate"]:r for r in addendum["candidates"]})
        verify=[]
        for r in seq:
            name=r["name"]
            h=digest(r["sequence"])
            assert reg[name]["sequence_sha256"]==original[name]["sequence_sha256"]==h
            assert reg[name]["target_id"]==t
            assert original[name]["decision"]=="no_conflict_with_available_local_refs"
            verify.append(dict(candidate=name,sequence_sha256=h,local_novelty=original[name]["decision"]))
        sums=json.loads((p/"FINAL_PREFLIGHT.json").read_text())
        assert sums["rows"]==len(seq) and sums["local_format_pass"] and not sums["uploaded"] and not sums["submitted"]
        assert sums["official_novelty"]=="unverified"
        assert sums["audit_sha256"]==sha(NOV/"novelty-summary.tsv")
        audit.append(dict(track=t,draft=version,rows=verify,manifest=manifest,
                          draft_sequences_sha256=sha(p/"sequences.csv"),official_novelty="unverified",
                          uploaded=False,submitted=False))
    historical=NOV/"preflights/tl1a-historical-recheck-round2.json"
    h=json.loads(historical.read_text())
    refs=json.loads((NOV/"novelty-audit.json").read_text())["source_fasta_sha256"]
    assert h["pinned_reference_manifest_sha256"]==sha(NOV/"novelty-audit.json")
    assert h["retained_draft_sha256"]==audit[0]["draft_sequences_sha256"]
    assert all(refs[x]==digest for x,digest in h["reference_sha256"].items())
    assert {r["candidate"] for r in h["candidates"]}=={"tl_g53a_r31q","tl_i79t_contact_53A"}
    assert all(r["sequence_sha256"]==reg[r["candidate"]]["sequence_sha256"] for r in h["candidates"])
    result = dict(verified_drafts=audit,novelty_archive_manifest=rec,reusable_preflight_manifest=pre,
                  historical_candidate_preflight={r["candidate"]:r["decision"] for r in h["candidates"]},
                  historical_preflight_sha256=sha(historical),original_candidates=len(reg),
                  official_novelty="unverified",uploaded=False,submitted=False)
    (HERE/"draft-evidence-check.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({x["track"]:len(x["rows"]) for x in audit}))

def feature_coverage():
    path=CAL/"selector"
    f=table(path/"pre-complex-features.tsv")
    y=table(path/"proxy-labels.tsv")
    a=table(HERE/"archive-candidate-groups.tsv")
    byid={r["candidate"]:r for r in a}
    fq={(r["target"],r["candidate_id"]):r for r in f}
    labels=Counter((r["target"],r["candidate_id"]) for r in y)
    states=Counter((r["target"],r["geometry_pass"],r["single_fold_state"]) for r in f)
    assert len({(r["target"],r["seq_sha256"]) for r in f})==len(f)
    assert not ({"PAE","best_pair_min","merged_min"} & set(f[0]))
    routes=[]
    for t in DRAFTS:
        d={k[1] for k in labels if k[0]==t}
        pred=[r for r in f if r["target"]==t]
        groups={byid[c]["fold_group"] for c in d if c in byid and byid[c]["fold_group"]}
        faces={byid[c]["footprint_group"] for c in d if c in byid and byid[c]["footprint_group"]}
        routes.append(dict(track=t,feature_candidates=len(pred),labelled_candidates=len(d),
                           labelled_fold_families=len(groups),labelled_footprint_groups=len(faces),
                           labelled_candidates_missing_pre_refold_features=[c for c in sorted(d) if (t,c) not in fq]))
    result=dict(feature_rows=len(f),proxy_label_rows=len(y),observed_candidates=len(labels),
                coverage=routes,state_counts=[dict(track=t,geometry=g,monomer=m,n=n) for (t,g,m),n in sorted(states.items())],
                training="deferred",
                why="Only selected observations; outcome missingness is not failure. Same-target fold families are insufficient for a balanced, independent grouped holdout.",
                recommendation="Freeze features before the complex prediction; reserve a small stratified exploration slot in future rounds.")
    (HERE/"selector-coverage.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    main()
    feature_coverage()

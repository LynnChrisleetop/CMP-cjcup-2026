"""Verify draft snapshots, known reference coverage and family representation offline."""
import csv
import hashlib
import json
import re
import subprocess
import sys
from collections import Counter
from difflib import SequenceMatcher
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]
OLD = PROJECT / "evaluations/two-track-motif-epitope-20261125"
NOVELTY = PROJECT / "evaluations/two-track-calibration-20261125/novelty"
sys.path.insert(0, str(OLD / "evidence"))
from archive_audit import PRIMARY_PATH, ca_and_seq, fit_cover, distances, footprint, jaccard

TL_A53N = "tl_fixed2_next_a53n"
IL_CORE = ("il7_long_design_7_1", "il7ra_surface_followup_1", "il7_boltz_independent_design_3_0",
           "il7_independent_surface_f847376e8d")

def read(path, delimiter="\t"):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))

def load(path):
    return json.loads(path.read_text())

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def hash_sequence(seq):
    return hashlib.sha256(seq.encode("ascii")).hexdigest()

def count_families(rows):
    return {key: dict(sorted(Counter(x[key] or "unknown" for x in rows).items()))
            for key in ("sequence_group", "fold_group", "footprint_group")}

def a53n_structural_extension(archive, older_ids):
    ref = ca_and_seq(PRIMARY_PATH["TL1A"])[1]
    chain_ids = "ABC"
    source = {}
    for key in older_ids:
        p = (PROJECT / archive[("TL1A",key)]["representative_path"]).with_name("model.pdb")
        coords = ca_and_seq(p)[1]
        mapping = footprint(coords, ref, "TL1A", chain_ids, {ch: d < 8 for ch,d in distances(coords, chain_ids).items()})
        source[key] = p, coords, mapping
    comparisons = []
    for s in (65,66):
        p = OLD/f"TL1A/A/inference/seed{s}/{TL_A53N}/model.pdb"
        coords = ca_and_seq(p)[1]
        mapping = footprint(coords, ref, "TL1A", chain_ids, {ch: d < 8 for ch,d in distances(coords, chain_ids).items()})
        for key, (ppath, pcoords, pmapping) in source.items():
            rmsd, coverage, method = fit_cover(coords["D"], pcoords["D"])
            jc = max((jaccard(x[2],y[2]) for x in mapping for y in pmapping), default=0)
            comparisons.append(dict(seed=s, candidate=TL_A53N, comparison=key, aligned_RMSD_A=rmsd,
                                    reciprocal_coverage=coverage, method=method, max_footprint_Jaccard=jc,
                                    candidate_structure=str(p.relative_to(PROJECT)), candidate_structure_SHA256=sha(p),
                                    comparison_structure=str(ppath.relative_to(PROJECT)), comparison_structure_SHA256=sha(ppath)))
    return comparisons

def audit_track(track, archive, registry, reference_file, references):
    p = PROJECT/"submissions"/track/"20261125_v08"
    subprocess.run(["sha256sum","--quiet","-c","SHA256SUMS"], cwd=p, check=True)
    seq_rows = read(p/"sequences.csv",",")
    mapping = {r["name"]:r for r in read(p/"candidate_mapping.tsv")}
    preflight = load(p/"FINAL_PREFLIGHT.json")
    names = [r["name"] for r in seq_rows]
    assert 1 <= len(names) <= 20 and len(names)==len(set(names))==len(mapping)==preflight["rows"]
    assert set(names)==set(mapping)
    local_novelty = {r["candidate"]:r for r in read(p/"NOVELTY_PREFLIGHT.tsv")}
    novelty_files = {p/"NOVELTY_PREFLIGHT.tsv"}
    overlays = [PROJECT/src for src in preflight.get("round_novelty_sources", [])]
    if (p/"NEW_CANDIDATE_NOVELTY.json").exists():
        overlays.append(p/"NEW_CANDIDATE_NOVELTY.json")
    overlay_sources = {}
    for f in overlays:
        payload = load(f)
        assert payload["official_novelty"]=="unverified"
        assert not payload["uploaded"] and not payload["submitted"]
        assert payload["pinned_reference_manifest_sha256"] == sha(reference_file)
        assert all(references[(PROJECT/ref).resolve()]==digest for ref,digest in payload["reference_sha256"].items())
        novelty_files.add(f)
        if f.name == "NEW_CANDIDATE_NOVELTY.json":
            prior = PROJECT / "submissions"/track/preflight["previous_version"]/"sequences.csv"
            assert payload["retained_draft_sha256"] == sha(prior)
        for row in payload["candidates"]:
            if row["candidate"] in local_novelty:
                previously = local_novelty[row["candidate"]]
                assert previously["sequence_sha256"] == row["sequence_sha256"]
                assert previously["decision"] == row["decision"]
            local_novelty[row["candidate"]]=row
            overlay_sources[row["candidate"]]=str(f.relative_to(PROJECT))
    assert sha(PROJECT/preflight["local_novelty_audit"]) == preflight["audit_sha256"]
    assert preflight["official_novelty"]=="unverified" and not preflight["uploaded"] and not preflight["submitted"]
    assert preflight["server_validation"]=="not run"
    duplicates, inspected = [], []
    seen = []
    for d in seq_rows:
        name, seq = d["name"], d["sequence"]
        assert re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]{40,100}", seq)
        digest = hash_sequence(seq)
        reg = registry[(track,name)]
        assert reg["sequence_sha256"] == digest and len(seq)==int(reg["length_aa"])
        n = local_novelty[name]
        assert n["sequence_sha256"]==digest and n["decision"]=="no_conflict_with_available_local_refs"
        for previous in seen:
            m = SequenceMatcher(None, previous["sequence"], seq, autojunk=False).find_longest_match()
            if m.size/len(previous["sequence"]) > 0.90:
                duplicates.append(dict(earlier=previous["name"], later=name, length=m.size,
                                       coverage_of_earlier=m.size/len(previous["sequence"])))
        seen.append(d)
        a = archive[(track,name)]
        inspected.append(dict(candidate=name, track=track, role=mapping[name]["role"], candidate_SHA256=digest,
                              novelty=n["decision"], novelty_document=overlay_sources.get(name,str((p/"NOVELTY_PREFLIGHT.tsv").relative_to(PROJECT))),
                              sequence_group=a["sequence_group"], fold_group=a["fold_group"], footprint_group=a["footprint_group"],
                              archive_decision=a["decision"], archive_reason=a["reason"],
                              representative_path=a["representative_path"],
                              group_evidence="archived representative" if a["fold_group"] else "awaiting current-round match"))
    assert len({x["candidate_SHA256"] for x in inspected})==len(seq_rows)
    assert not duplicates, duplicates
    extension = []
    if track=="TL1A":
        older_ids = [m["candidate"] for m in inspected if m["candidate"]!=TL_A53N]
        extension = a53n_structural_extension(archive, older_ids)
        a53n = next(m for m in inspected if m["candidate"]==TL_A53N)
        fixed2 = next(m for m in inspected if m["candidate"]=="tl_prospective_fixed_2")
        same_fold = all(x["aligned_RMSD_A"] is not None and x["aligned_RMSD_A"]<=2
                        and x["reciprocal_coverage"]>=.8 for x in extension)
        same_face = all(x["max_footprint_Jaccard"]>=.6 for x in extension)
        if same_fold:
            a53n["fold_group"]=fixed2["fold_group"]
        if same_face:
            a53n["footprint_group"]=fixed2["footprint_group"]
        a53n["group_evidence"] = "holdout seeds 65/66 compared with four retained representatives"
        a53n["archive_decision"] = "conditional_property_backup"
        a53n["archive_reason"] = "retained proximity to existing fold/face with open alternate-profile hard clash review"
    core = [m for m in inspected if m["candidate"] in IL_CORE] if track=="IL7RA" else [m for m in inspected if m["candidate"]!=TL_A53N]
    return dict(path=str(p.relative_to(PROJECT)), rows=len(inspected), draft_checksums_pass=True,
                official_novelty=preflight["official_novelty"], server_validation=preflight["server_validation"], submitted=False,
                rule_duplicate_scan=dict(method="longest exact contiguous segment covers >90% of earlier candidate", hits=duplicates),
                all_rows_families=count_families(inspected), core_rows=len(core), core_rows_families=count_families(core),
                candidates=inspected, additional_group_evidence=extension,
                input_files={str(f.relative_to(PROJECT)):sha(f) for f in sorted(novelty_files|{p/"sequences.csv",p/"candidate_mapping.tsv",p/"FINAL_PREFLIGHT.json", p/"SHA256SUMS"})})

def main():
    registry = {(r["target_id"],r["candidate_id"]):r for r in read(PROJECT/"registry/candidates.tsv")}
    archive = {(r["target"],r["candidate"]):r for r in read(OLD/"evidence/archive-candidate-groups.tsv")}
    reference_file=NOVELTY/"novelty-audit.json"
    inputs = load(reference_file)
    references = inputs["source_fasta_sha256"]
    for f, digest in references.items():
        assert sha(PROJECT/f)==digest, f
    out = {"reference_manifest_SHA256":sha(reference_file),
           "reference_sources": list(inputs["sources"]), "source_hashes_verified":len(references),
           "reference_counts":inputs["counts"],
           "public_coverage_gaps": {"TL1A":"No identified public known-positive TL1A minibinder in pinned reference set.",
                                    "IL7RA":"Protein CREATE has two published validated variants, but no corresponding reference sequences verified in the pinned set.",
                                    "both":"No access to frozen organizer reference database, prospective cross-team submissions or exact cutoff implementation."},
           "tracks": {t:audit_track(t, archive, registry, reference_file, {(PROJECT/f).resolve(): h for f,h in references.items()}) for t in ("TL1A","IL7RA")}}
    (HERE/"draft-coverage-report.json").write_text(json.dumps(out,indent=2)+"\n")
    merged = [x for t in out["tracks"].values() for x in t["candidates"]]
    with (HERE/"draft-family-review.tsv").open("w",newline="") as f:
        writer=csv.DictWriter(f, fieldnames=list(merged[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(merged)
    print(json.dumps({t:{"rows":v["rows"], "fold_families":v["all_rows_families"]["fold_group"],
                         "footprint_families":v["all_rows_families"]["footprint_group"]} for t,v in out["tracks"].items()}))

if __name__ == "__main__":
    main()

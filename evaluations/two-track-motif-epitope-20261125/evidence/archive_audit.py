"""Read-only archive audit. Writes tabular results only in this run branch."""
import csv
import hashlib
import itertools
import json
import re
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import PDBParser
from Bio.PDB.ccealign import run_cealign
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NEW_RUN = HERE.parent
EVAL = ROOT / "evaluations"
CAL = EVAL / "two-track-calibration-20261125"
BRIDGE = CAL / "bridge"
DRAFTS = {"TL1A": "20261125_v07", "IL7RA": "20261125_v08"}
PRIMARY = {"TL1A": "tl_prospective_fixed_2", "IL7RA": "il7_long_design_7_1"}
PRIMARY_PROFILE = {"TL1A": "history", "IL7RA": "paper_schedule"}
PRIORITY = [
    "tl_prospective_fixed_2", "tl1a_surface_followup_1", "alt80_design_3_0", "alt80_R60K",
    "tl_g53a_r31q", "tl_i79t_contact_53A", "tl_solmpnn_a11e_a14r",
    "tl_alt26_contact_28", "tl_alt28_surface_79T", "il7_long_design_7_1",
    "il7ra_surface_followup_1", "il7_boltz_independent_design_3_0",
    "il7_independent_surface_f847376e8d", "il7_long_design_3_1", "shared_face_03",
    "il7_exp_design_0_1", "il7_exp_design_2_1",
]
PROFILES = {"history": (20, 200, 134), "paper_schedule": (10, 100, 68)}
ASSET_NAMES = ["result.json", "model.pdb", "confidence-native.npz", "schedule-trace.json"]
PRIMARY_PATH = {
    "TL1A": CAL / "independent/TL1A/seed61/tl_prospective_fixed_2/model.pdb",
    "IL7RA": EVAL / "il7ra-holdout-20261125/seed54/il7_long_design_7_1/model.pdb",
}
parser = PDBParser(QUIET=True)

def relative(path):
    return str(path.relative_to(ROOT))

def table(path, delimiter="\t"):
    with path.open(newline="") as inp:
        return list(csv.DictReader(inp, delimiter=delimiter))

def write_tsv(name, rows, fields=None):
    if fields is None:
        fields = list(dict.fromkeys(key for row in rows for key in row))
    with (HERE / name).open("w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

@lru_cache(maxsize=None)
def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()

def seq_hash(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()

def json_text(x):
    return json.dumps(x, ensure_ascii=False, sort_keys=True, separators=(",", ":"))

def source_stamp(path):
    for directory in path.parents:
        if directory == ROOT:
            break
        for name in ("predict.py", "ensemble_fold.py"):
            program = directory / name
            if program.is_file():
                return relative(program), sha(program)
    return "", ""

def kabsch(x, y):
    xm, ym = x.mean(axis=0), y.mean(axis=0)
    u, _, v = np.linalg.svd((x - xm).T @ (y - ym))
    rotation = u @ np.diag([1.0, 1.0, np.linalg.det(u @ v)]) @ v
    translation = ym - xm @ rotation
    rmsd = np.sqrt(np.mean(np.sum((x @ rotation + translation - y) ** 2, axis=1)))
    return rotation, translation, float(rmsd)

def distances(ca, chains):
    return {ch: cdist(ca[ch], ca["D"]) for ch in chains}

def ca_and_seq(path):
    structure = parser.get_structure("model", path)[0]
    ids = [ch.id for ch in structure]
    ca, seq = {}, {}
    for ch in structure:
        residues = list(ch.get_residues())
        if any("CA" not in r for r in residues):
            raise ValueError("missing_residue_CA")
        ca[ch.id] = np.asarray([r["CA"].coord for r in residues], dtype=np.float64)
        if not np.isfinite(ca[ch.id]).all():
            raise ValueError("non_finite_CA")
        seq[ch.id] = "".join(seq1(r.resname) for r in residues)
    return ids, ca, seq

def score(x):
    good = x < 10
    n = good.sum(axis=1)
    d0 = np.maximum(1, 1.24 * np.cbrt(np.maximum(n, 19) - 15) - 1.8)
    return float(((good / (1 + (x / d0[:, None]) ** 2)).sum(axis=1) / np.maximum(n, 1)).max())

def summarize_block(x, contact):
    observed = x[contact]
    return dict(score=score(x), contact_count=int(contact.sum()), low_PAE_contacts=int((observed < 10).sum()),
                all_low_PAE=int((x < 10).sum()), all_elements=x.size,
                contact_p50=float(np.median(observed)) if len(observed) else None,
                contact_p90=float(np.quantile(observed, .9)) if len(observed) else None)

def pae_metrics(pae, chains, length, contact):
    off = len(chains) * length
    direction, nums = {}, []
    for i, ch in enumerate(chains):
        sl = slice(i * length, (i+1) * length)
        direction[f"{ch}_to_D"] = summarize_block(pae[sl, off:], contact[ch])
        direction[f"D_to_{ch}"] = summarize_block(pae[off:, sl], contact[ch].T)
        nums.append(min(direction[f"{ch}_to_D"]["score"], direction[f"D_to_{ch}"]["score"]))
    return dict(best_pair_min=max(nums), worst_pair_min=min(nums),
                merged_min=min(score(pae[:off, off:]), score(pae[off:, :off])),
                directions=direction)

def footprint(ca, reference, target, chains, contact):
    if target == "TL1A":
        fixed = slice(16, 180)
    else:
        edges = np.flatnonzero((cdist(reference["A"], reference["D"]) < 8).any(axis=1))
        fixed = sorted({j for i in edges for j in range(max(0, i-7), min(219, i+8))})
    x = np.concatenate([ca[ch][fixed] for ch in chains])
    fits = []
    for perm in itertools.permutations(chains):
        y = np.concatenate([reference[ch][fixed] for ch in perm])
        _r, _t, rmsd = kabsch(x, y)
        if rmsd <= 3:
            vertices = {(q, int(i)) for ch, q in zip(chains, perm)
                        for i in np.flatnonzero(contact[ch].any(axis=1))}
            fits.append(("".join(perm), rmsd, vertices))
    return fits

def jaccard(a, b):
    return len(a & b) / len(a | b) if a and b else 0

def fit_cover(x, y):
    if len(x) == len(y):
        _, _, rmsd = kabsch(x, y)
        if rmsd <= 2:
            return rmsd, 1.0, "ordered_CA"
    candidates = run_cealign(x.tolist(), y.tolist(), 8, 30)
    if not candidates:
        return None, 0, "CE_no_alignment"
    top = []
    for candidate in candidates:
        a, b = candidate.path
        cover = min(len(a) / len(x), len(b) / len(y))
        if cover < .8:
            continue
        _, _, rmsd = kabsch(x[a], y[b])
        top.append((rmsd, cover))
    if top:
        rmsd, cov = min(top, key=lambda pair: (pair[0], -pair[1]))
        return rmsd, cov, "CE"
    return None, max(min(q.length / len(x), q.length / len(y)) for q in candidates), "CE_partial"

def seq_cover(x, y, aligner):
    intervals = aligner.align(x, y)[0].aligned
    count, identical = 0, 0
    for a, b in zip(*intervals):
        one, two = x[a[0]:a[1]], y[b[0]:b[1]]
        identical += sum(p == q for p, q in zip(one, two))
        count += len(one)
    return identical / max(1, count), count / max(len(x), len(y))

def stance(candidate, records, novelty, is_draft):
    if candidate in ("tl_prospective_fixed_2", "il7_long_design_7_1"):
        return "paired_control", "current_primary"
    if candidate in ("tl_g53a_r31q", "tl_i79t_contact_53A"):
        return "historical_rescreen", "multiple_A100_standard_records; matched_primary_and_new_seed_missing; " + novelty
    if candidate in ("tl_solmpnn_a11e_a14r", "tl_alt26_contact_28", "tl_alt28_surface_79T"):
        return "archive_related_reserve", "same_footprint_family_and_priority_representatives_already_selected"
    if candidate in ("il7ra_surface_followup_1", "il7_boltz_independent_design_3_0",
                     "il7_independent_surface_f847376e8d", "tl1a_surface_followup_1"):
        return "retain_verified_backup", "reusable_evidence; property_or_structure_recheck_only"
    if candidate == "il7_long_design_3_1":
        return "conditional_reserve", "earlier_score_and_pose_but_archived_seed55_interface_loss"
    if candidate == "shared_face_03":
        return "internal_control", "two_available_seed_pairs_with_weak_direction_confidence"
    if candidate in ("il7_exp_design_0_1", "il7_exp_design_2_1"):
        return "low_evidence_reserve", "archived_directional_min_far_below_same_era_primary"
    if is_draft:
        return "retain_draft_for_master_review", "already_in_retained_draft; " + novelty
    if not records:
        return "unassessed_structure", "no_full_target_standard_PAE_bundle_verified"
    return "archive_review_only", "screen_grade_evidence_or_group_representative_covers_family"

def main():
    rr = table(ROOT / "registry/candidates.tsv")
    er = table(ROOT / "registry/evaluations.tsv")
    ae = table(EVAL / "competition-ipsae-min-audit-20261123/all-evaluations.tsv")
    target_cfg = {t: json.loads((CAL / "registration" / f"{t}-target-input-manifest.json").read_text())
                  for t in PRIMARY}
    refs = {t: ca_and_seq(p)[1] for t, p in PRIMARY_PATH.items()}
    by_id = {r["candidate_id"]: r for r in rr}
    registry_groups = defaultdict(list)
    for r in rr:
        registry_groups[(r["target_id"], r["sequence_sha256"])].append(r["candidate_id"])
    digest_errors = [r["candidate_id"] for r in rr if seq_hash(r["sequence"]) != r["sequence_sha256"]]
    if digest_errors:
        raise ValueError(f"Registry sequence-hash conflicts: {digest_errors}")
    by_registered_path = defaultdict(list)
    for r in er:
        if r["summary_path"]:
            by_registered_path[Path(r["summary_path"])].append(r)
    by_archive_path = defaultdict(list)
    for r in ae:
        if r["source"]:
            by_archive_path[Path(r["source"])].append(r)
    unlinked, summary, full = [], [], {}
    artifact_hashes = {}
    results = set()
    for area in (EVAL, ROOT / "runs"):
        results.update(p for p in area.rglob("result.json") if not p.is_relative_to(NEW_RUN))
    found_paths = {p.relative_to(ROOT) for p in results}
    for p in sorted(results):
        rel = p.relative_to(ROOT)
        primary_info = by_registered_path.get(rel, [])
        historical = by_archive_path.get(rel, [])
        row = dict(path=str(rel), registry_links=len(primary_info), historical_audit_links=len(historical))
        try:
            meta = json.loads(p.read_text())
            label = meta.get("id", p.parent.name)
            row.update(id=label, seed=meta.get("seed", ""), loops=meta.get("loops", ""),
                       schedule_entries=meta.get("sampling_steps", ""), recorded_effective_steps=meta.get("executed_sampling_steps", ""),
                       gpu=meta.get("gpu", ""), precision=meta.get("precision", ""), msa_sha256=meta.get("msa_sha256", ""),
                       code_path="", code_sha256="", archive_status="partial")
            for asset in ASSET_NAMES:
                q = p.parent / asset
                if q.is_file():
                    artifact_hashes[relative(q)] = sha(q)
            have = [name for name in ASSET_NAMES[:3] if (p.parent / name).is_file()]
            row["bundle_members"] = ",".join(have)
            if len(have) < 3:
                raise ValueError("missing_" + ",".join(x for x in ASSET_NAMES[:3] if x not in have))
            ids, ca, seq = ca_and_seq(p.with_name("model.pdb"))
            target = next((t for t, m in target_cfg.items()
                           if ids == m["full_evaluation_target_chains"] + ["D"] and
                           all(len(seq[ch]) == m["residues_per_chain"]
                               and seq_hash(seq[ch]) == m["target_sequence_sha256"] for ch in m["full_evaluation_target_chains"])), None)
            if target is None:
                raise ValueError("target_sequence_or_chain_order_not_verified")
            row["target"] = target
            cfg = target_cfg[target]
            digest = seq_hash(seq["D"])
            names = registry_groups.get((target, digest), [])
            if label in by_id and by_id[label]["sequence_sha256"] != digest:
                row["registered_id_mismatch"] = True
                raise ValueError("label_matches_registry_but_sequence_hash_differs")
            if primary_info and any(r["sequence_sha256"] and r["sequence_sha256"] != digest for r in primary_info):
                raise ValueError("summary_path_registry_hash_differs")
            row["sequence_sha256"] = digest
            row["aliases"] = ",".join(names)
            runtime = (meta.get("loops"), meta.get("sampling_steps"))
            profile = next((n for n, (_, _, _) in PROFILES.items() if runtime == PROFILES[n][:2]), "unmapped")
            actual_steps = meta.get("executed_sampling_steps")
            if profile != "unmapped" and actual_steps is not None and actual_steps != PROFILES[profile][2]:
                raise ValueError("effective_steps_disagree_with_profile")
            row["profile"] = profile
            row["effective_steps_provenance"] = "recorded" if actual_steps is not None else "profile_inferred" if profile != "unmapped" else "unknown"
            row["code_path"], row["code_sha256"] = source_stamp(p)
            with np.load(p.with_name("confidence-native.npz"), allow_pickle=False) as scores:
                pae = scores["pae_angstrom"]
            n = sum(map(len, seq.values()))
            if pae.shape != (n, n) or not np.isfinite(pae).all():
                raise ValueError("PAE_token_count_or_finiteness")
            chains = cfg["full_evaluation_target_chains"]
            contact = {ch: arr < 8 for ch, arr in distances(ca, chains).items()}
            metric = pae_metrics(pae, chains, cfg["residues_per_chain"], contact)
            mappings = footprint(ca, refs[target], target, chains, contact)
            row.update({k:v for k,v in metric.items() if k != "directions"})
            row["direction_metrics_json"] = json_text(metric["directions"])
            row["valid_target_maps"] = len(mappings)
            row["contacts_per_chain"] = json_text({ch: int(cm.sum()) for ch, cm in contact.items()})
            row["verified_standard_MSA"] = meta.get("msa_sha256") == cfg["target_msa_file_sha256"]
            row["complete_standard_contract"] = bool(row["verified_standard_MSA"]
                and meta.get("binder_msa") == cfg["binder_msa"] and meta.get("templates") is False
                and meta.get("samples") == 1 and profile != "unmapped")
            row["archive_status"] = "verified_full_standard" if row["complete_standard_contract"] else "verified_full_other_inputs"
            if not names:
                unlinked.append(dict(path=str(rel), id=label, target=target, sequence_sha256=digest))
            full[rel] = (row, ca["D"], mappings, seq["D"])
        except (ValueError, KeyError, OSError, TypeError) as exc:
            reason = str(exc)
            # Parser and schema errors should not echo structural record contents.
            row["issue"] = reason if re.fullmatch(r"[A-Za-z][A-Za-z0-9_,-]*", reason) else type(exc).__name__
        summary.append(row)
    missing = sorted(set(by_registered_path) | set(by_archive_path) - found_paths)
    # Registry paths may also be outside the two enumerated archive trees.
    missing = [p for p in missing if p not in found_paths]
    for p in missing:
        summary.append(dict(path=str(p), archive_status="listed_without_archive_asset",
                            registry_links=len(by_registered_path.get(p, [])),
                            historical_audit_links=len(by_archive_path.get(p, []))))
    candidates, artifact_index = [], defaultdict(list)
    for r in summary:
        if r.get("target") and r.get("sequence_sha256"):
            artifact_index[(r["target"], r["sequence_sha256"])].append(r)
    reps = {}
    def rank(bundle):
        a = bundle[0]
        return (not a["complete_standard_contract"], a["profile"] != PRIMARY_PROFILE[a["target"]],
                "A100" not in a["gpu"], not a["valid_target_maps"], int(a["seed"]), a["path"])
    for bundle in full.values():
        a = bundle[0]
        key = a["target"], a["sequence_sha256"]
        if key not in reps or rank(bundle) < rank(reps[key]):
            reps[key] = bundle
    prior = {name:i for i,name in enumerate(PRIORITY)}
    all_keys = sorted(registry_groups.keys() | reps.keys(),
                      key=lambda key: (key[0], min((prior.get(x, 10**5) for x in registry_groups.get(key, [])),default=10**5),key[1]))
    def display(key):
        return min(registry_groups.get(key) or [reps[key][0]["id"]], key=lambda label: (prior.get(label,10**5),label))
    sim = {}
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score, aligner.extend_gap_score, aligner.end_gap_score = -10, -1, 0
    complete_genome = {k: by_id[display(k)]["sequence"] if k in registry_groups else reps[k][3] for k in all_keys}
    pairs = []
    for a, b in itertools.combinations(all_keys, 2):
        if a[0] != b[0]:
            continue
        identity, coverage = seq_cover(complete_genome[a], complete_genome[b], aligner)
        p = dict(target=a[0], candidate1=display(a), candidate2=display(b), aa_identity=identity, mutual_coverage=coverage,
                 seq_near=bool(identity >= .90 and coverage >= .8))
        if a in reps and b in reps and reps[a][0]["complete_standard_contract"] and reps[b][0]["complete_standard_contract"]:
            _, xa, ma, _ = reps[a]
            _, xb, mb, _ = reps[b]
            rmsd, cov, method = fit_cover(xa, xb)
            max_jac = max((jaccard(x[2], y[2]) for x in ma for y in mb), default=None)
            p.update(fold_rmsd_A=rmsd, fold_coverage=cov, fold_method=method,
                     fold_near=bool(rmsd is not None and rmsd <= 2 and cov >= .8),
                     footprint_Jaccard=max_jac, footprint_near=bool(max_jac is not None and max_jac >= .60))
        sim[frozenset((a,b))] = p
        pairs.append(p)
    groups = {}
    for kind, usable in (("seq", all_keys), ("fold", [k for k in all_keys if k in reps and reps[k][0]["complete_standard_contract"]]),
                         ("footprint", [k for k in all_keys if k in reps and reps[k][0]["complete_standard_contract"] and reps[k][2]])):
        clusters = []
        for key in usable:
            pick = next((g for g in clusters if all(sim.get(frozenset((key, v)), {}).get(kind+"_near", False) for v in g)), None)
            if pick is None:
                pick = []
                clusters.append(pick)
            pick.append(key)
        groups[kind] = {key: f"{key[0]}_{kind}_{index:03d}" for index,g in enumerate(clusters,1) for key in g}
    draft_names = {}
    novelty_archive = {}
    for t, code in DRAFTS.items():
        dest = ROOT / "submissions" / t / code
        draft_names[t] = {r["name"]:r["role"] for r in table(dest / "candidate_mapping.tsv")}
    preflight = CAL / "novelty/preflights/tl1a-historical-recheck-round2.json"
    pre = json.loads(preflight.read_text())
    if sha(ROOT / "submissions/TL1A/20261125_v07/sequences.csv") == pre["retained_draft_sha256"]:
        novelty_archive.update({d["candidate"]:d["decision"] for d in pre["candidates"]
                                if d["candidate"] in by_id and by_id[d["candidate"]]["sequence_sha256"] == d["sequence_sha256"]})
    for key in all_keys:
        cid = display(key)
        t, digest = key
        subset = sorted((r for r in artifact_index[key] if r.get("complete_standard_contract")),
                        key=lambda r:(r["profile"],r["seed"],r["path"]))
        grid = defaultdict(list)
        for r in subset:
            keygroup = f'{r["profile"]}@{r["gpu"]}@{r["precision"]}'
            grid[keygroup].append(f'{r["seed"]}:{r["best_pair_min"]:.5f}')
        ref = reps.get(key)
        # Duplicate aliases remain explicit while identical sequences occupy one cluster slot.
        aliases = registry_groups.get(key) or [cid]
        for name in aliases:
            current = draft_names[t].get(name, "")
            novelty = novelty_archive.get(name,"local_candidate_check_when_nominate")
            disposition, reason = stance(name, subset, novelty, current)
            candidates.append(dict(target=t, candidate=name, sequence_sha256=digest, canonical=cid,
                draft_role=current, registry_status=by_id.get(name,{}).get("status","unregistered"),
                sequence_group=groups["seq"].get(key,""), fold_group=groups["fold"].get(key,""),
                footprint_group=groups["footprint"].get(key,""),
                representative_path=ref[0]["path"] if ref else "", standard_bundles=len(subset),
                observed_seed_scores_by_profile_gpu_precision=json_text(dict(grid)),
                decision=disposition, reason=reason))
    write_tsv("archive-bundles.tsv", summary)
    write_tsv("archive-candidate-groups.tsv", candidates)
    write_tsv("archive-pairwise.tsv", pairs)
    write_tsv("archive-unregistered-id.tsv", unlinked, ["path","id","target","sequence_sha256"])
    with (HERE / "archive-source-SHA256SUMS").open("w") as stream:
        for name, digest in sorted(artifact_hashes.items()):
            stream.write(f"{digest}  {name}\n")
    result = dict(registry_rows=len(rr), registered_hash_groups=len(registry_groups), evaluation_rows=len(er),
        legacy_audit_rows=len(ae), local_result_paths=len(results), asset_hash_count=len(artifact_hashes),
        missing_index_paths=len(missing), archive_status_counts=Counter(x.get("archive_status","") for x in summary),
        partial_reasons=Counter(x["issue"] for x in summary if "issue" in x),
        full_standard_candidates_by_track=Counter(k[0] for k,v in reps.items() if v[0]["complete_standard_contract"]),
        representative_seeds_rule="standard contract first, local primary profile, A100, usable target mapping, earliest seed, lexical path",
        cluster_counts={n:len(set(g.values())) for n,g in groups.items()},
        grouping="deterministic complete link; sequence identity≥0.90 mutual coverage≥0.80; binder-only RMSD≤2 Å CE coverage≥0.80; target-fixed footprint Jaccard≥0.60 over physically fitted mappings, contacts Cα<8 Å",
        caveats=["Proxy evidence from complete archived PPI model bundles; no wet assay or official novelty inferred.",
                 "Representative clusters are exploratory, not admission gates; preserved per-seed structures and zero values remain independent.",
                 "Shared-target Protomer swap only when proper-fit target core RMSD≤3 Å; unmappable poses are left unassigned.",
                 "Historical schedule effective steps inferred only where a trace is absent; criterion direction retained."],
        profile_manifest_sha256=sha(BRIDGE / "profiles.json"), input_registry_sha256=sha(ROOT/"registry/candidates.tsv"),
        input_evaluations_sha256=sha(ROOT/"registry/evaluations.tsv"), old_audit_sha256=sha(EVAL/"competition-ipsae-min-audit-20261123/all-evaluations.tsv"),
        provisional_nominees=[r for r in candidates if r["decision"]=="historical_rescreen"])
    (HERE/"archive-summary.json").write_text(json.dumps(result, indent=2, ensure_ascii=False)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k.endswith("_counts") or k in ("registry_rows","registered_hash_groups","local_result_paths","missing_index_paths","full_standard_candidates_by_track")},ensure_ascii=False))

if __name__ == "__main__":
    main()

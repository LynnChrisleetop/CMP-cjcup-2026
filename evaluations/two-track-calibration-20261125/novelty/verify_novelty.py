import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices

root = Path(__file__).resolve().parent
project = root.parents[2]
archive = project / "evaluations/TL1A/developability-novelty-v11-20261118/novelty"
il7_patents = project / "runs/IL7RA/interface-n182-20261122/patents/references.fasta"
alpha = set("ACDEFGHIKLMNPQRSTVWY")
rules_url = "https://aiprotein.sjtu.edu.cn/rules"
public = root / "public"


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def parse_fasta(path):
    header = None
    chunks = []
    with path.open() as f:
        for raw in f:
            line = raw.strip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks).upper()
                header = line[1:]
                chunks = []
            elif line:
                chunks.append(line)
    if header is not None:
        yield header, "".join(chunks).upper()


def seq_id(header):
    return header.split()[0]


def exact_cover(query, target):
    # An identical segment must cover strictly >90% of the earlier record.
    minimum = len(target) * 9 // 10 + 1
    if minimum > len(query):
        return 0
    for length in range(min(len(query), len(target)), minimum - 1, -1):
        if any(target[i:i+length] in query for i in range(len(target)-length+1)):
            return length
    return 0


def add_references(path, source, track, classify, abbreviate=seq_id):
    refs = []
    for h,s in parse_fasta(path):
        cls = classify(h,s)
        if cls:
            refs.append(dict(ref=abbreviate(h), seq=s, source=source, track=track, category=cls))
    return refs


def git_sha(path):
    data = path.read_bytes()
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def aligner(mode):
    aln = PairwiseAligner()
    aln.mode = mode
    aln.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aln.open_gap_score = -10
    aln.extend_gap_score = -1
    if mode == "global":
        aln.end_gap_score = 0
    return aln


def align_metrics(query, ref, method, align):
    alignment = align.align(query, ref)[0]
    blocks = alignment.coordinates
    diagonal = [i for i in range(blocks.shape[1] - 1) if all(blocks[:, i+1] > blocks[:, i])]
    if not diagonal:
        return None
    starting, ending = diagonal[0], diagonal[-1]+1
    q_start, r_start = map(int, blocks[:, starting])
    q_end, r_end = map(int, blocks[:, ending])
    matches = 0
    columns = 0
    for i in range(starting, ending):
        a, b = blocks[:, i]
        c, d = blocks[:, i+1]
        columns += int(max(c-a, d-b))
        if c>a and d>b:
            matches += sum(x==y for x,y in zip(query[a:c], ref[b:d]))
    assert columns and 0 <= matches <= columns
    return dict(alignment=method, identity=matches/columns, matches=matches, alignment_columns=columns,
                query_coverage=(q_end-q_start)/len(query), reference_coverage=(r_end-r_start)/len(ref),
                query_start=q_start+1, query_end=q_end, reference_start=r_start+1, reference_end=r_end)


def novelty_threshold(hit):
    # Earlier/reference and candidate denominator alternatives retained.
    n = hit["matches"]
    a = hit["alignment_columns"]
    if n*10 <= 7*a:
        return ""
    q = hit["query_coverage"] >= .80
    t = hit["reference_coverage"] >= .80
    return "both" if q and t else "candidate" if q else "reference" if t else ""


queries = dict(parse_fasta(root / "queries/drafts.fasta"))
manifest = json.loads((root / "queries/drafts-manifest.json").read_text())
lookup = {r["query_id"]:r for r in manifest}
assert len(manifest) == len(queries) and set(queries) == set(lookup)
assert all(set(s) <= alpha and 40 <= len(s) <= 100 for s in queries.values())

tree = json.loads((public / "rfdiff-tree.json").read_text())
tree_files = {row["path"]:row["sha"] for row in tree["tree"] if row["type"] == "blob"}
assert git_sha(public / "rfdiff-sequences.fasta") == tree_files["original_data/IL7Ra_binders_sequences.fasta"]
assert git_sha(public / "rfdiff-screening.csv") == tree_files["original_data/IL7Ra_binders_screening_results.csv"]
with (public / "rfdiff-screening.csv").open() as f:
    label = {r["AF2_prediction"]:r["Binder"] for r in csv.DictReader(f)}
assert len(label) == 95 and Counter(label.values()) == {"True":32,"False":63}
rf = add_references(public/"rfdiff-sequences.fasta", "IL7RA_Watson2023_RFdiffusion", "IL7RA",
    lambda h,s: "known_same_target_binder" if label[seq_id(h)] == "True" else "published_tested_not_positive")
assert set(label) == {r["ref"] for r in rf}
cao = add_references(public/"cao-7OPB.fasta","IL7RA_Cao2022_PDB_7OPB","IL7RA",
    lambda h,s:"known_same_target_binder" if h.startswith("7OPB_2|") and "|IL7R binder|" in h else None)
assert len(cao) == 1
maksym = add_references(public/"maksymenko-FigS20-curated.fasta","IL7RA_Maksymenko2025_FigS20","IL7RA",
    lambda h,s:"known_same_target_binder" if h not in {"des02","des05"} else "published_not_validated_positive")
assert {r["ref"] for r in maksym} == {f"des{i:02d}" for i in range(1,9)}

alpha_proteo = add_references(public/"alphaproteo-IL7RA.fasta","IL7RA_AlphaProteo2024_TableS7","IL7RA",
    lambda h,s:"known_same_target_binder")
assert {r["ref"] for r in alpha_proteo} == {"GDM_IL7RA_70","GDM_IL7RA_5","GDM_IL7RA_83"}

tl_patents = archive/"patent-supplement.fasta"
tl = add_references(tl_patents,"TL1A_patents_mixed_extractions","TL1A",lambda h,s:"patent_record_type_unconfirmed")
il = add_references(il7_patents,"IL7RA_patents_mixed_extractions","IL7RA",lambda h,s:"patent_record_type_unconfirmed")
refs = defaultdict(list)
excluded = Counter()
for x in tl + il + rf + cao + maksym + alpha_proteo:
    if len(x["seq"]) < 16 or not set(x["seq"]) <= alpha:
        excluded[x["source"]] += 1
    else:
        refs[x["track"]].append(x)

broad_files = [root/"broad"/"pdb-proteins.tsv",root/"broad"/"swissprot.tsv"]
assert (root/"broad"/"COMPLETE").exists() and all(x.stat().st_size for x in broad_files)
best_broad_q80 = defaultdict(dict)
broad_rows = Counter()
for fp in broad_files:
    with fp.open() as f:
        for row in csv.reader(f,delimiter="\t"):
            q,target,reported,ident,aln,qs,qe,ql,ts,te,tleng,evalue,bits = row
            ident,aln,qs,qe,ql,ts,te,tleng = map(int,(ident,aln,qs,qe,ql,ts,te,tleng))
            assert q in lookup and ql == lookup[q]["length"] and (not float(reported) or ident > 0)
            hit = dict(reference=target, identity=ident/aln, matches=ident, alignment_columns=aln,
                       query_coverage=(qe-qs+1)/ql, reference_coverage=(te-ts+1)/tleng, evalue=float(evalue))
            broad_rows[fp.stem] += 1
            previous = best_broad_q80[q].get(fp.stem)
            if hit["query_coverage"] >= .80 and (previous is None or hit["identity"] > previous["identity"]):
                best_broad_q80[q][fp.stem] = hit

# For broad exact duplicates use a deterministic scan, independent of MMseqs hit caps.
# Records of length less than 16 are counted as out-of-scope fragments.
dbs = {"pdb-proteins":archive/"pdb-proteins.fasta","swissprot":archive/"swissprot.fasta"}
broad_totals = {}
broad_exact = defaultdict(list)
for name,path in dbs.items():
    counts = Counter()
    max_q = max(map(len,queries.values()))
    for header,ref in parse_fasta(path):
        counts["total"] += 1
        if len(ref) < 16:
            counts["shorter_than_16"] += 1
            continue
        minimum = 9*len(ref)//10+1
        if minimum > max_q:
            counts["too_long_to_cover"] += 1
            continue
        counts["exact_scanned"] += 1
        kmers = [ref[i:i+minimum] for i in range(len(ref)-minimum+1)]
        for q,seq in queries.items():
            if len(seq)>=minimum and any(k in seq for k in kmers):
                n=exact_cover(seq,ref)
                broad_exact[q].append(dict(source=name,ref=seq_id(header),match_length=n,
                                         query_coverage=n/len(seq),reference_coverage=n/len(ref)))
    broad_totals[name]=counts

alignment_methods = {m:aligner(m) for m in ["local", "global"]}
candidate_reports = []
targeted_alignments = []
same_team = defaultdict(list)
for qname, q in queries.items():
    m = lookup[qname]
    for earlier in (x for x in manifest if x["track"]==m["track"] and x["order"]<m["order"]):
        s=queries[earlier["query_id"]]
        if (n:=exact_cover(q,s)):
            same_team[qname].append(dict(earlier_id=earlier["candidate"],match_length=n,
                query_coverage=n/len(q),reference_coverage=n/len(s)))
    known, review, targeted_exact = [],[],[]
    best_covered = {}
    for reference in refs[m["track"]]:
        s = reference["seq"]
        annotation = {k:reference[k] for k in ["source","ref","category"]}
        if (n:=exact_cover(q,s)):
            targeted_exact.append(dict(**annotation,match_length=n,query_coverage=n/len(q),
                                     reference_coverage=n/len(s)))
        for name,model in alignment_methods.items():
            result = align_metrics(q,s,name,model)
            if result is None:
                continue
            hit = dict(**annotation,**result)
            hit["coverage_threshold_trigger"] = novelty_threshold(hit)
            targeted_alignments.append(dict(query_id=qname,candidate=m["candidate"],**hit))
            if max(hit["query_coverage"],hit["reference_coverage"]) >= .80:
                previous = best_covered.get(hit["category"])
                if previous is None or hit["identity"] > previous["identity"]:
                    best_covered[hit["category"]] = hit
            if hit["coverage_threshold_trigger"]:
                (known if hit["category"] == "known_same_target_binder" else review).append(hit)
    if same_team[qname] or broad_exact[qname] or targeted_exact or known:
        decision = "candidate_conflict_review"
    elif review:
        decision = "reference_identity_review"
    else:
        decision = "no_conflict_with_available_local_refs"
    candidate_reports.append(dict(**m,broad_best_query_coverage_80=best_broad_q80[qname],
        best_targeted_alignment_coverage_80=best_covered,earlier_draft_duplicate_hits=same_team[qname],
        broad_exact_duplicate_hits=broad_exact[qname],targeted_exact_duplicate_hits=targeted_exact,
        known_same_target_threshold_hits=known,unclassified_or_nonpositive_threshold_hits=review,
        decision=decision))

with (root/"targeted-alignments.tsv").open("w",newline="") as stream:
    writer=csv.DictWriter(stream,fieldnames=list(targeted_alignments[0]),delimiter="\t")
    writer.writeheader()
    writer.writerows(targeted_alignments)
with (root/"novelty-summary.tsv").open("w",newline="") as stream:
    writer=csv.writer(stream,delimiter="\t")
    writer.writerow(("track","draft","candidate","length","sequence_sha256","decision","team_exact",
                    "broad_exact","targeted_exact","known_70_80","other_70_80"))
    for r in candidate_reports:
        writer.writerow([r[k] for k in ("track","draft","candidate","length","sequence_sha256","decision")] +
                        [len(r[k]) for k in ("earlier_draft_duplicate_hits","broad_exact_duplicate_hits",
                        "targeted_exact_duplicate_hits","known_same_target_threshold_hits",
                        "unclassified_or_nonpositive_threshold_hits")])
sources = {
    "rules": rules_url,
    "PDB": json.loads((archive/"pdb-db-metadata.json").read_text()),
    "UniProtKB_reviewed": json.loads((archive/"swissprot-db-metadata.json").read_text()),
    "TL1A_patents": json.loads((archive/"patent-scope.json").read_text()),
    "IL7RA_patents": json.loads((il7_patents.with_name("coverage.json")).read_text()),
    "RFdiffusion_IL7RA": {"paper":"https://www.nature.com/articles/s41586-023-06415-8",
        "dataset":"https://github.com/adaptyvbio/rfdiff_il7ra/tree/main/original_data", "pinned_tree_sha":tree["sha"],
        "tested":len(rf), "binder_positive":32},
    "AlphaProteo2024_IL7RA": {"paper":"https://arxiv.org/abs/2409.08022",
        "author_pdf":"https://storage.googleapis.com/deepmind-media/DeepMind.com/Blog/alphaproteo-generates-novel-proteins-for-biology-and-health-research/AlphaProteo2024.pdf",
        "sequence_extraction":"PDF page 43 (Table S7), three designs; RFdiffusion control already in Watson dataset",
        "binder_positive":len(alpha_proteo)},
    "Cao2022_IL7RA": {"PDB":"https://www.rcsb.org/structure/7OPB","chain_entity":"7OPB_2; chains D/E/F"},
    "Maksymenko2025_IL7RA": {"paper":"https://doi.org/10.1002/advs.202502015",
        "supplement":"https://pmc-oa-opendata.s3.amazonaws.com/PMC12412469.1/ADVS-12-e02015-s001.pdf",
        "sequence_extraction":"manual transcription of Figure S20 (PDF page 23); untagged design, omitted alignment gaps",
        "tested_or_attempted":8, "binder_positive":6},
}
report = dict(sources=sources,
    source_fasta_sha256={str(x if x.is_relative_to(root) else x.relative_to(project)):sha(x) for x in
        [*dbs.values(),tl_patents,il7_patents,public/"rfdiff-sequences.fasta",public/"rfdiff-screening.csv",
         public/"cao-7OPB.fasta",public/"maksymenko-FigS20-curated.fasta",public/"maksymenko-supporting.pdf",
         public/"alphaproteo-IL7RA.fasta",public/"alphaproteo-2024.pdf"]},
    counts=dict(broad_exact_record_counts=broad_totals,broad_mmseqs_hit_rows=broad_rows,
        targeted_records={t:dict(Counter(r["source"] for r in a)) for t,a in refs.items()},
        excluded_targeted_records=excluded),
    bounds=dict(duplicate="100% identity and strict >90% earlier/reference coverage",
        same_target_minibinder="strict >70% identity at >=80% coverage is flagged. Candidate and reference denominators reported.",
        caveats=["Unknown official frozen library and reviewer implementation.",
            "Public known positives covered in the check come from selected target-annotated sources only.",
            "Patent files mix sequence fragments and different molecule classes; threshold flags there need manual adjudication.",
            "Broad exact scan excludes very short records (<16 aa) as fragments and cannot cover missing libraries.",
            "Targeted BLOSUM62 affine local and end-free global pairwise alignments are a reproducible approximation.",
            "No verified same-target TL1A minibinder positives in this selected targeted library; TL1A target-specific gate remains evidence-limited."]),
    team_candidates=candidate_reports, official_novelty="unverified",uploaded=False,submitted=False)
(root/"novelty-audit.json").write_text(json.dumps(report,indent=2)+"\n")
print("number of candidates",len(candidate_reports), "decisions",dict(Counter(r["decision"] for r in candidate_reports)))
print("targeted",report["counts"]["targeted_records"])

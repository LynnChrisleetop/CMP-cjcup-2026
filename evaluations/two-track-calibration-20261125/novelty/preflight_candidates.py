"""Check private AA candidates against retained draft rows and pinned references offline."""
import argparse
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]
ARCHIVE = PROJECT / "evaluations/TL1A/developability-novelty-v11-20261118/novelty"
PUBLIC = HERE / "public"
PROTEIN = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]{40,100}")
AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")


def sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def fasta(text):
    header = None
    seq = []
    for raw in text:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(seq)
            header = line[1:]
            seq = []
        elif header is None:
            raise ValueError("FASTA sequence line before a header")
        else:
            seq.append(line)
    if header is not None:
        yield header, "".join(seq)


def fasta_path(path):
    with path.open() as stream:
        yield from fasta(stream)


def table(path, columns, delimiter):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        if not set(columns) <= set(reader.fieldnames or []):
            raise ValueError(f"Expected columns {columns}, found {reader.fieldnames}")
        return [(row[columns[0]], row[columns[1]]) for row in reader]


def load_queries(args):
    fmt = args.format
    if fmt == "auto":
        suffix = args.input.suffix.lower()
        fmt = {"tsv": "tsv", "csv": "csv"}.get(suffix.lstrip("."), "fasta")
    if fmt == "fasta":
        rows = [(header.split()[0] if header else "", seq) for header, seq in fasta_path(args.input)]
    else:
        rows = table(args.input, (args.id_column, args.sequence_column), "\t" if fmt == "tsv" else ",")
    if not rows:
        raise ValueError("Candidate input is empty")
    seen = set()
    for name, seq in rows:
        if not name or not re.fullmatch(r"[A-Za-z0-9_.:-]+", name):
            raise ValueError("Candidate IDs must contain only letters, numbers, '.', '_', ':', or '-'")
        if name in seen:
            raise ValueError(f"Duplicate candidate ID in input: {name}")
        if not seq or not PROTEIN.fullmatch(seq):
            # The output never prints the candidate sequence.
            raise ValueError(f"{name}: expected 40–100 uppercase standard amino acids")
        seen.add(name)
    return rows


def exact_overlap(query, earlier):
    minimum = len(earlier) * 9 // 10 + 1
    if minimum > len(query):
        return 0
    for length in range(min(len(query), len(earlier)), minimum - 1, -1):
        if any(earlier[i:i+length] in query for i in range(len(earlier)-length+1)):
            return length
    return 0


def exact_evidence(query, ref, name, source, length):
    return dict(reference=name, source=source, exact_contiguous_aa=length,
                query_coverage=length/len(query), reference_coverage=length/len(ref))


def references(track):
    if track == "TL1A":
        yield ARCHIVE / "patent-supplement.fasta", "TL1A_patents_mixed_extractions", set()
        return
    patents = PROJECT / "runs/IL7RA/interface-n182-20261122/patents/references.fasta"
    yield patents, "IL7RA_patents_mixed_extractions", set()
    with (PUBLIC / "rfdiff-screening.csv").open() as stream:
        positive = {r["AF2_prediction"] for r in csv.DictReader(stream) if r["Binder"] == "True"}
    assert len(positive) == 32
    yield PUBLIC / "rfdiff-sequences.fasta", "IL7RA_Watson2023_RFdiffusion", positive
    yield PUBLIC / "cao-7OPB.fasta", "IL7RA_Cao2022_PDB_7OPB", {
        header.split()[0] for header, _ in fasta_path(PUBLIC / "cao-7OPB.fasta")
        if header.startswith("7OPB_2|") and "|IL7R binder|" in header}
    yield PUBLIC / "maksymenko-FigS20-curated.fasta", "IL7RA_Maksymenko2025_FigS20", {
        f"des{n:02d}" for n in (1, 3, 4, 6, 7, 8)}
    yield PUBLIC / "alphaproteo-IL7RA.fasta", "IL7RA_AlphaProteo2024_TableS7", {
        "GDM_IL7RA_70", "GDM_IL7RA_5", "GDM_IL7RA_83"}


def models():
    result = {}
    for mode in ("local", "global"):
        aligner = PairwiseAligner()
        aligner.mode = mode
        aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
        aligner.open_gap_score = -10
        aligner.extend_gap_score = -1
        if mode == "global":
            aligner.end_gap_score = 0
        result[mode] = aligner
    return result


def align_result(query, ref, aligner):
    try:
        coordinates = aligner.align(query, ref)[0].coordinates
    except IndexError:
        return None
    blocks = [i for i in range(coordinates.shape[1]-1)
              if all(coordinates[:, i+1] > coordinates[:, i])]
    if not blocks:
        return None
    start, stop = blocks[0], blocks[-1]+1
    qstart, rstart = coordinates[:, start]
    qend, rend = coordinates[:, stop]
    count = matches = 0
    for i in range(start, stop):
        a,b = coordinates[:, i]
        c,d = coordinates[:, i+1]
        count += int(max(c-a, d-b))
        if c > a and d > b:
            matches += sum(x == y for x,y in zip(query[a:c], ref[b:d]))
    return dict(matches=matches, alignment_columns=count, identity=matches/count,
                query_coverage=float(qend-qstart)/len(query), reference_coverage=float(rend-rstart)/len(ref),
                query_start=int(qstart)+1, query_end=int(qend),
                reference_start=int(rstart)+1, reference_end=int(rend))


def checked_digest(path, pinned):
    key = str(path) if path.is_relative_to(HERE) else str(path.relative_to(PROJECT))
    digest = sha256(path)
    if digest != pinned.get(key):
        raise ValueError(f"Reference changed from pinned audit manifest: {path.name}")
    return digest


def compare_draft(queries, draft_rows):
    results = defaultdict(list)
    prior = [("retained_draft", identifier, sequence) for identifier, sequence in draft_rows]
    for name, seq in queries:
        for source, other, ref in prior:
            if n := exact_overlap(seq, ref):
                results[name].append(exact_evidence(seq, ref, other, source, n))
        prior.append(("new_candidate_input_earlier_row", name, seq))
    return results


def compare_broad(queries, pinned):
    digests, counts, match = {}, {}, defaultdict(list)
    limit = max(len(seq) for _,seq in queries)
    for library in ("pdb-proteins", "swissprot"):
        path = ARCHIVE / f"{library}.fasta"
        digests[str(path.relative_to(PROJECT))] = checked_digest(path, pinned)
        counter = Counter()
        for header, seq in fasta_path(path):
            counter["records"] += 1
            if len(seq) < 16:
                counter["excluded_short_fragment"] += 1
            elif len(seq) * 9 // 10 + 1 <= limit:
                counter["exact_scanned"] += 1
                for name, query in queries:
                    if n := exact_overlap(query, seq):
                        match[name].append(exact_evidence(query, seq, header.split()[0], library, n))
        counts[library] = dict(counter)
    return digests, counts, match


def compare_targeted(track, queries, pinned):
    digests, counts = {}, {}
    exact, positives, review, strongest = [defaultdict(list) for _ in range(3)] + [defaultdict(dict)]
    aligners = models()
    if track == "IL7RA":
        labels = PUBLIC / "rfdiff-screening.csv"
        digests[str(labels.relative_to(PROJECT))] = checked_digest(labels, pinned)
    for path, source, pos in references(track):
        digests[str(path.relative_to(PROJECT))] = checked_digest(path, pinned)
        count = Counter()
        for header, seq in fasta_path(path):
            name = header.split()[0]
            confirmed = name in pos
            if source == "IL7RA_Cao2022_PDB_7OPB" and not confirmed:
                continue
            if len(seq) < 16 or not set(seq) <= AMINO_ACIDS:
                count["excluded"] += 1
                continue
            count["compared"] += 1
            count["confirmed_positive"] += confirmed
            for query, qseq in queries:
                if n := exact_overlap(qseq, seq):
                    exact[query].append(exact_evidence(qseq,seq,name,source,n))
                for mode, aligner in aligners.items():
                    hit = align_result(qseq, seq, aligner)
                    if hit is None or max(hit["query_coverage"], hit["reference_coverage"]) < .8:
                        continue
                    hit.update(reference=name,source=source,alignment_mode=mode,known_same_target=confirmed)
                    kind = "known_same_target" if confirmed else "other_targeted"
                    existing = strongest[query].get(kind)
                    if existing is None or hit["identity"] > existing["identity"]:
                        strongest[query][kind] = hit
                    if 10*hit["matches"] > 7*hit["alignment_columns"]:
                        (positives if confirmed else review)[query].append(hit)
        counts[source] = dict(count)
    return digests, counts, exact, positives, review, strongest


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--track", required=True, choices=("TL1A", "IL7RA"))
    p.add_argument("--input", required=True, type=Path, help="Private file already on the shared host")
    p.add_argument("--format", choices=("auto","fasta","tsv","csv"), default="auto")
    p.add_argument("--id-column", default="name", help="For TSV/CSV only")
    p.add_argument("--sequence-column", default="sequence", help="For TSV/CSV only")
    p.add_argument("--draft-version", default="20261125_v07")
    p.add_argument("--output-name", required=True, help="Unique JSON report name inside novelty/preflights")
    args = p.parse_args()
    if not re.fullmatch(r"\d{8}_v\d+", args.draft_version):
        p.error("--draft-version must have form YYYYMMDD_vNN")
    if not re.fullmatch(r"[A-Za-z0-9_-]+", args.output_name):
        p.error("--output-name may contain letters, digits, underscores and hyphens")
    output = HERE / "preflights" / (args.output_name + ".json")
    if output.exists():
        p.error(f"Output already exists: {output.name}")
    queries = load_queries(args)
    draft = PROJECT / "submissions" / args.track / args.draft_version / "sequences.csv"
    draft_rows = table(draft, ("name", "sequence"), ",")
    ids = {name for name,_ in draft_rows}
    if not 1 <= len(draft_rows) <= 20 or len(ids) != len(draft_rows):
        raise ValueError("Retained draft has duplicate IDs or invalid row count")
    if not all(PROTEIN.fullmatch(seq) for _,seq in draft_rows):
        raise ValueError("Retained draft contains invalid sequence")
    previous_audit = HERE / "novelty-audit.json"
    pinned = json.loads(previous_audit.read_text())["source_fasta_sha256"]
    internal = compare_draft(queries, draft_rows)
    broad_hash, broad_count, broad_exact = compare_broad(queries, pinned)
    target_hash, target_count, targeted_exact, positives, review, strongest = compare_targeted(args.track,queries,pinned)
    rows = []
    for name, seq in queries:
        if name in ids or internal[name] or broad_exact[name] or targeted_exact[name] or positives[name]:
            decision = "conflict_review"
        elif review[name]:
            decision = "reference_identity_review"
        else:
            decision = "no_conflict_with_available_local_refs"
        rows.append(dict(candidate=name, length=len(seq), sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                         decision=decision, name_already_in_draft=name in ids, draft_or_batch_exact=internal[name],
                         broad_exact=broad_exact[name], targeted_exact=targeted_exact[name], known_70_80=positives[name],
                         other_70_80_review=review[name], strongest_covered_targeted=strongest[name]))
    report = dict(track=args.track,draft=args.draft_version,draft_rows=len(draft_rows),
                  retained_draft_sha256=sha256(draft),input_sha256=sha256(args.input),
                  pinned_reference_manifest_sha256=sha256(previous_audit),
                  reference_sha256={**broad_hash, **target_hash},broad_counts=broad_count,target_counts=target_count,
                  rules_url="https://aiprotein.sjtu.edu.cn/rules",
                  caveats=["A 100% identical retained/reference fragment covering >90% of the earlier sequence is conservatively flagged.",
                           "Targeted >70% identity at >=80% candidate or reference coverage is reported, including both coverages.",
                           "PDB and Swiss-Prot checks screen for exact duplicate fragments using snapshots. Broad short fragments <16 aa are excluded.",
                           "Selected TL1A references do not establish a comprehensive verified same-target minibinder-positive library.",
                           "Experimental binding evidence and official novelty are separate. Official alignment and frozen database unverified."],
                  candidates=rows, official_novelty="unverified",uploaded=False,submitted=False)
    output.parent.mkdir(exist_ok=True)
    with output.open("x") as dest:
        json.dump(report, dest, indent=2)
        dest.write("\n")
    print(json.dumps(dict(output=str(output),decisions=dict(Counter(row["decision"] for row in rows)))))


if __name__ == "__main__":
    main()

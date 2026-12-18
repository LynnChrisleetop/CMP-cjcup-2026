#!/usr/bin/env python3
"""Local self-check using the committee's stated rules and the project's MMseqs2 settings.

Duplicate: identity = 100% and coverage of the sequence length > 90%.
Antibodies are compared on IMGT CDRs only.
Known-reference screen: identity > 70% at coverage >= 80% is flagged.
Minibinders have no CDR, so that screen uses the full sequence.
"""
import csv, subprocess
from pathlib import Path

from anarci import anarci

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
HERE = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/official-selfcheck-20261128")
ARCHIVE = ROOT / "evaluations/TL1A/developability-novelty-v11-20261118/novelty"
NOVEL = ROOT / "evaluations/two-track-calibration-20261125/novelty/public"
MMSEQS = "/pyg-vepfs/public/qlw/nf-pipelines/tools/mmseqs/bin/mmseqs"
CDR = {"CDR1": range(27, 39), "CDR2": range(56, 66), "CDR3": range(105, 118)}

QUERIES = [
    ("IL7RA", ROOT / "submissions/IL7RA/20261128_v15/sequences.csv"),
    ("TL1A", ROOT / "submissions/TL1A/20261128_v14/sequences.csv"),
]


def read_csv(path):
    rows = []
    with path.open() as f:
        for row in csv.DictReader(f):
            rows.append((row["name"], row["sequence"].strip().upper()))
    return rows


def write_fasta(path, records):
    with path.open("w") as f:
        for name, seq in records:
            f.write(f">{name}\n{seq}\n")


def cdr_sequence(seq):
    numbered, _, _ = anarci([("q", seq)], scheme="imgt", output=False, allow=set("HKL"))
    if not numbered or numbered[0] is None:
        return None
    domain = numbered[0][0][0]
    by_pos = {}
    for (pos, ins), aa in domain:
        if aa != "-":
            by_pos.setdefault(pos, []).append(aa)
    parts = []
    for name, positions in CDR.items():
        parts.append("".join(aa for pos in positions for aa in by_pos.get(pos, [])))
    joined = "".join(parts)
    return joined or None


def mmseqs(query, db, out, work):
    if work.exists():
        subprocess.run([MMSEQS, "rmdb", str(work)], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    cmd = [
        MMSEQS, "easy-search", str(query), str(db), str(out), str(work),
        "--threads", "8", "--split-memory-limit", "8G", "-s", "7.5", "--max-seqs", "50",
        "--mask", "0", "--comp-bias-corr", "0", "-e", "10", "--alignment-mode", "3",
        "--format-output", "query,target,fident,nident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits",
    ]
    subprocess.run(cmd, check=True)


def parse_hits(path):
    hits = []
    if not path.exists() or path.stat().st_size == 0:
        return hits
    for line in path.read_text().splitlines():
        q, t, fident, nident, alnlen, qs, qe, ql, ts, te, tl, evalue, bits = line.split("\t")
        ql, tl = int(ql), int(tl)
        qs, qe, ts, te = int(qs), int(qe), int(ts), int(te)
        ident = float(fident)
        qcov = (qe - qs + 1) / ql
        tcov = (te - ts + 1) / tl
        hits.append(dict(query=q, target=t.split()[0], identity=ident, qcov=qcov, tcov=tcov,
                         evalue=float(evalue)))
    return hits


def gate(hit):
    duplicate = hit["identity"] >= 0.999 and (hit["qcov"] > 0.90 or hit["tcov"] > 0.90)
    similar = hit["identity"] > 0.70 and (hit["qcov"] >= 0.80 or hit["tcov"] >= 0.80)
    return duplicate, similar


def best(hits, query):
    rows = [h for h in hits if h["query"] == query and h["target"] != query]
    if not rows:
        return None
    return max(rows, key=lambda h: (h["identity"], max(h["qcov"], h["tcov"])))


def main():
    HERE.mkdir(exist_ok=True)
    records = []
    for track, path in QUERIES:
        for name, seq in read_csv(path):
            records.append((f"{track}|{name}", track, name, seq))
    write_fasta(HERE / "queries.fasta", [(qid, seq) for qid, _, _, seq in records])

    team = []
    for csv_path in sorted((ROOT / "submissions").glob("*/*/sequences.csv")):
        track = csv_path.parents[1].name
        version = csv_path.parent.name
        for name, seq in read_csv(csv_path):
            team.append((f"{track}|{version}|{name}", seq))
    write_fasta(HERE / "team_sequences.fasta", team)

    targeted = []
    for fasta in [
        NOVEL / "rfdiff-sequences.fasta",
        NOVEL / "cao-7OPB.fasta",
        NOVEL / "maksymenko-FigS20-curated.fasta",
        NOVEL / "alphaproteo-IL7RA.fasta",
        ARCHIVE / "patent-supplement.fasta",
        ROOT / "runs/IL7RA/interface-n182-20261122/patents/references.fasta",
    ]:
        if not fasta.exists():
            continue
        header = None
        chunks = []
        for line in fasta.read_text().splitlines():
            if line.startswith(">"):
                if header is not None:
                    targeted.append((header, "".join(chunks)))
                header = f"{fasta.stem}|{line[1:].split()[0]}"
                chunks = []
            elif line.strip():
                chunks.append(line.strip().upper())
        if header is not None:
            targeted.append((header, "".join(chunks)))
    write_fasta(HERE / "targeted.fasta", targeted)

    searches = {
        "team": HERE / "team_sequences.fasta",
        "self": HERE / "queries.fasta",
        "targeted": HERE / "targeted.fasta",
        "pdb": ARCHIVE / "pdb-proteins.fasta",
        "swissprot": ARCHIVE / "swissprot.fasta",
    }
    all_hits = {}
    for name, db in searches.items():
        out = HERE / f"{name}.m8"
        print(f"mmseqs {name}", flush=True)
        mmseqs(HERE / "queries.fasta", db, out, HERE / f"{name}-work")
        all_hits[name] = parse_hits(out)

    rows = []
    for qid, track, name, seq in records:
        cdr = cdr_sequence(seq)
        flags = []
        for db, hits in all_hits.items():
            for hit in hits:
                if hit["query"] != qid or hit["target"] == qid:
                    continue
                if db == "team" and hit["target"].endswith(f"|{name}"):
                    continue
                duplicate, similar = gate(hit)
                if duplicate:
                    flags.append(("duplicate_100_90", db, hit))
                elif similar and db != "self":
                    flags.append(("reference_70_80", db, hit))
        decision = "pass"
        if any(k == "duplicate_100_90" for k, _, _ in flags):
            decision = "duplicate_100_90"
        elif any(k == "reference_70_80" for k, _, _ in flags):
            decision = "reference_70_80"
        top = {db: best(all_hits[db], qid) for db in searches}
        def fmt(hit):
            if hit is None:
                return ""
            return f"{hit['identity']:.3f}/{max(hit['qcov'], hit['tcov']):.3f}/{hit['target'][:80]}"
        rows.append(dict(
            track=track, name=name, length=len(seq),
            anarci_imgt_cdr="not_an_antibody" if cdr is None else cdr,
            decision=decision,
            n_duplicate=sum(k == "duplicate_100_90" for k, _, _ in flags),
            n_reference_70_80=sum(k == "reference_70_80" for k, _, _ in flags),
            best_pdb=fmt(top["pdb"]),
            best_swissprot=fmt(top["swissprot"]),
            best_targeted=fmt(top["targeted"]),
            best_team=fmt(top["team"]),
        ))
        print(f"{track} {name} {decision} cdr={rows[-1]['anarci_imgt_cdr'][:24]}", flush=True)

    fields = list(rows[0])
    with (HERE / "SELF_CHECK.tsv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print("done", len(rows), flush=True)


if __name__ == "__main__":
    main()

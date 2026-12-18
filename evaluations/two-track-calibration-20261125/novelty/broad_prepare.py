from pathlib import Path
import csv, hashlib, json, re

project = Path.cwd().parents[2]
expected = {"TL1A": 5, "IL7RA": 7}
rows = []
for track, count in expected.items():
    draft_dir = project / "submissions" / track
    draft = max(p for p in draft_dir.iterdir() if p.is_dir() and re.fullmatch(r"\d{8}_v\d+", p.name))
    path = draft / "sequences.csv"
    with path.open() as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == ["name", "sequence"], reader.fieldnames
        draft_rows = list(reader)
    ids = [row["name"] for row in draft_rows]
    if not 1 <= len(ids) <= 20 or len(set(ids)) != len(ids):
        raise ValueError(f"{track} draft must contain 1–20 uniquely named designs")
    for order, row in enumerate(draft_rows, 1):
        sequence = row["sequence"]
        if not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]{40,100}", sequence):
            raise ValueError(f"{track}:{row['name']} fails alphabet or length")
        rows.append(dict(track=track, draft=draft.name, order=order, candidate=row["name"],
                         query_id=f"{track}_{order:02d}", length=len(sequence),
                         sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                         draft_sha256=hashlib.sha256(path.read_bytes()).hexdigest(), sequence=sequence))
with open("queries/drafts.fasta", "w") as stream:
    for row in rows:
        stream.write(f">{row['query_id']}\n{row['sequence']}\n")
with open("queries/drafts-manifest.json", "w") as stream:
    json.dump([{k:v for k,v in r.items() if k != "sequence"} for r in rows], stream, indent=2)
print("draft counts", {k: sum(r["track"] == k for r in rows) for k in expected})

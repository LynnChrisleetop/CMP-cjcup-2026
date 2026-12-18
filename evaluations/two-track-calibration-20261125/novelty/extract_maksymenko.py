from pathlib import Path
from pypdf import PdfReader
p = Path("public/maksymenko-supporting.pdf")
r = PdfReader(p)
parts = []
for i,page in enumerate(r.pages,1):
    parts.append(f"\nPAGE {i}\n{page.extract_text(extraction_mode='layout') or ''}")
Path("public/maksymenko-supporting.txt").write_text("\n".join(parts))
print(len(r.pages),sum(map(len,parts)))

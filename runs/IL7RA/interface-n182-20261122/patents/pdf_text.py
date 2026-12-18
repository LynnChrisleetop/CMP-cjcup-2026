
from pathlib import Path
from pypdf import PdfReader
import concurrent.futures
r=Path(__file__).resolve().parent
def f(p):
 a=PdfReader(p)
 q=p.with_suffix('.txt')
 q.write_text('\n\f\n'.join((page.extract_text(extraction_mode='layout') or '') for page in a.pages),encoding='utf8')
 print(p.name,len(a.pages),q.stat().st_size,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as e:list(e.map(f,sorted(r.glob('*.pdf'))))

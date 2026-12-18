
import concurrent.futures
import json
import os
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parent
weights = root / "weights"
parts_root = root / "weight-parts"
parts_root.mkdir(exist_ok=True)
revision = "69869f737beffec5294845ede23db5fc0b4f509e"
base = f"https://huggingface.co/biohub/ESMFold2/resolve/{revision}"
files = dict(json.loads((root / "weights-files.json").read_text()))
part_size = 192 * 1024**2

def download_part(name, start, stop):
    path = parts_root / f"{name}.{start}"
    if path.exists() and path.stat().st_size == stop - start:
        return
    for attempt in range(3):
        staging = path.with_suffix(path.suffix + ".tmp")
        proc = subprocess.run(["curl", "-fsSL", "--connect-timeout", "15", "--max-time", "1200",
                               "-H", f"Range: bytes={start}-{stop - 1}", "-o", str(staging),
                               "-w", "%{http_code}", base + "/" + name], capture_output=True, text=True)
        if proc.returncode == 0 and proc.stdout == "206" and staging.stat().st_size == stop - start:
            staging.replace(path)
            print(name, start, stop, flush=True)
            return
        print("range retry", name, start, proc.returncode, proc.stdout, proc.stderr[-150:], flush=True)
    raise RuntimeError(f"Could not download {name} bytes {start}–{stop - 1}")

with concurrent.futures.ThreadPoolExecutor(max_workers=16) as pool:
    work = []
    for name, n in files.items():
        dest = weights / name
        if dest.exists() and dest.stat().st_size == n:
            continue
        if n < 1000000:
            subprocess.run(["curl", "-fsSL", "--retry", "4", "--max-time", "120", "-o", str(dest), base + "/" + name], check=True)
            assert dest.stat().st_size == n
            continue
        tasks = [pool.submit(download_part, name, start, min(start + part_size, n)) for start in range(0, n, part_size)]
        work.append((name, n, tasks))
    for name, n, tasks in work:
        for job in tasks:
            job.result()
        dest = weights / name
        temp = dest.with_suffix(dest.suffix + ".assemble")
        with temp.open("wb") as out:
            import shutil
            for start in range(0, n, part_size):
                with (parts_root / f"{name}.{start}").open("rb") as src:
                    shutil.copyfileobj(src, out, 8 * 1024**2)
        assert temp.stat().st_size == n
        temp.replace(dest)
        print("complete", name, n, flush=True)

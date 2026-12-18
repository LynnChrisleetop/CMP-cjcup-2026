#!/usr/bin/env python3
"""Bounded parallel range completion of the official archive; never marks it verified."""
import concurrent.futures,json,math,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
d=ROOT/'vendor/BindCraft/params'; partial=d/'alphafold_params_2022-12-06.tar.part'
total=5587968000
start=partial.stat().st_size
if start>=total: raise SystemExit('Already complete or oversized; use verifier')
parts=d/('ranges_from_'+str(start)); parts.mkdir(exist_ok=True)
size=math.ceil((total-start)/8)
ranges=[(i,start+i*size,min(total-1,start+(i+1)*size-1)) for i in range(8) if start+i*size<total]
def fetch(item):
 i,a,b=item; target=parts/str(i); header=parts/(str(i)+'.headers')
 if target.exists() and target.stat().st_size:
  expected='content-range: bytes '+str(a)+'-'+str(b)+'/'+str(total)
  if expected not in header.read_text().lower(): raise ValueError('Existing range provenance mismatch')
 for attempt in range(8):
  n=target.stat().st_size if target.exists() else 0
  if n==b-a+1: return i
  if n>b-a+1: raise ValueError('Oversized range')
  lo=a+n; chunk=parts/(str(i)+'.chunk'); hdr=parts/(str(i)+'.retryheaders')
  result=subprocess.run(['curl','--noproxy','*','-fLsS','--connect-timeout','15','--max-time','100','--speed-limit','100000','--speed-time','25','--range',str(lo)+'-'+str(b),'-D',str(hdr),'-o',str(chunk),'https://storage.googleapis.com/alphafold/alphafold_params_2022-12-06.tar'])
  expected='content-range: bytes '+str(lo)+'-'+str(b)+'/'+str(total)
  if hdr.exists() and expected in hdr.read_text().lower() and chunk.exists() and 0<chunk.stat().st_size<=b-lo+1:
   with target.open('ab') as out,chunk.open('rb') as f:
    while True:
     data=f.read(8*1024*1024)
     if not data: break
     out.write(data)
   # Record that this file is the prefix of its original validated range.
   header.write_text('content-range: bytes '+str(a)+'-'+str(b)+'/'+str(total))
   chunk.unlink()
  print('range',i,'attempt',attempt+1,'bytes',target.stat().st_size if target.exists() else 0,flush=True)
 raise RuntimeError('Range did not complete after bounded retries: '+str(i))
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for i in ex.map(fetch,ranges): print('range complete',i,flush=True)
if partial.stat().st_size!=start: raise RuntimeError('Concurrent modification detected')
with partial.open('ab') as out:
 for i,a,b in ranges:
  with (parts/str(i)).open('rb') as f:
   while True:
    block=f.read(8*1024*1024)
    if not block: break
    out.write(block)
print('Archive assembled; run checksum verifier',flush=True)

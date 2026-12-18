
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

r = Path(__file__).resolve().parent
expected = json.loads((r/'inputs/sequences.json').read_text())
target = str(SeqIO.read(r/'inputs/target.fasta','fasta').seq)
msa_hash = hashlib.sha256((r/'inputs/target.a3m').read_bytes()).hexdigest()
prior = {x['id']:x for x in json.loads((r.parent/'polar-direction-beta-v20-20261120/summary.json').read_text())}
parser = PDBParser(QUIET=True)
rows = []
files = []
for sid, seq in expected.items():
    d = r/'predictions'/sid
    x = json.loads((d/'result.json').read_text())
    assert x['id']==sid and x['msa_sha256']==msa_hash and x['target_msa_rows']==1024
    assert x['seed']==42 and x['samples']==1 and x['loops']==20 and x['sampling_steps']==200
    assert x['binder_msa']=='query only' and x['templates'] is False
    assert x['precision']=='native trunk, BF16 ESMC'
    chains = parser.get_structure(sid,d/'model.pdb')[0]
    assert [c.id for c in chains] == list('ABCD')
    assert [''.join(seq1(z.resname) for z in c if 'CA' in z) for c in chains]==[target]*3+[seq]
    with np.load(d/'confidence-native.npz') as arrays:
        pae=arrays['pae_angstrom']
        assert pae.shape==(620,620) and np.isfinite(pae).all()
    for cut in [10,15]:
        pairs=[l.split() for l in (d/f'model_{cut}_{cut}.txt').read_text().splitlines()]
        vals=[float(a[5]) for a in pairs if len(a)>6 and a[4]=='max' and 'D' in a[:2]]
        assert len(vals)==3 and all(math.isfinite(v) and 0<=v<=1 for v in vals)
        assert max(vals)==x['ipSAE'][str(cut)]
    x['AF2_mean_ipSAE10']=prior[sid]['AF2']['ipSAE10']['mean']
    x['OF3_mean_ipSAE10']=prior[sid]['OF3']['ipSAE10']['mean']
    rows.append(x)
    files.extend(d/n for n in ['result.json','model.cif','model.pdb','confidence-native.npz','model_10_10.txt','model_15_15.txt'])
rows.sort(key=lambda x:(-x['ipSAE']['10'],x['id']))
(r/'verified-ranking.json').write_text(json.dumps(rows,indent=2))
lines=['# TL1A ESMFold2 复评','',
    '完整公开版，单种子 42、单样本、20 loops、200 步、无模板。输入为标准目标 MSA，三条目标链各 180 aa，binder 仅自身序列。ipSAE 取 binder 与目标各链的最高链对分数。AF2、OF3 列为此前同一标准 MSA 的多预测均值。','',
    '|候选|ESMFold2 10/10|ESMFold2 15/15|AF2|OF3|','|---|---:|---:|---:|---:|']
for x in rows:
    lines.append(f"|{x['id']}|{x['ipSAE']['10']:.6f}|{x['ipSAE']['15']:.6f}|{x['AF2_mean_ipSAE10']:.6f}|{x['OF3_mean_ipSAE10']:.6f}|")
lines+=['','官方模型的权重版本和完整参数尚未核实。此复评是内部近似结果。初次将整个模型转换至 BF16 触发类型不匹配，最终两张 L4 均使用模型原生精度，仅 ESMC 使用 BF16。']
(r/'REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
files += [r/'verified-ranking.json',r/'REPORT.md',r/'inputs/target.a3m']
(r/'result-checksums.sha256').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in files))
print('\n'.join(lines))


from pathlib import Path
import json,hashlib,collections,subprocess
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
project=r.parents[2]
panel=json.loads((r/'clash-panel-expanded.json').read_text())
parser=PDBParser(QUIET=True)
rows=[]
for n,c in [(42,'A'),(43,'C'),(44,'C'),(45,'C')]:
    att=[x for x in panel if x['seed']==n and x['chain']==c]
    target_ok=[x for x in att if x['target_clashes']==0]
    allowed=[x for x in target_ok if x['binder_clashes']==0]
    complex_ok=[x for x in allowed if x['template'] in {'4BYH','3SGK'} and (('GAL' in x['sugars']) or x['sugars'].count('NAG')>=3)]
    joint=json.loads((r/f'expanded-seed{n}-joint.json').read_text())
    assert all(x['binder_clashes']==x['target_clashes']==0 for x in joint['representatives'].values())
    assert min(joint['glycan_glycan_min_distance_A'].values())>3.4
    fp=r/f'expanded-seed{n}-N133-glycans.pdb'
    m=parser.get_structure(str(n),fp)[0]
    source=(r.parent/'esmfold2-calibration-20261120/predictions/alt80_design_3_0' if n==42 else r.parent/'esmfold2-alt80-review-20261121'/f'seed{n}'/'alt80_design_3_0')/'model.pdb'
    plain=parser.get_structure('src',source)[0]
    rad={'C':1.70,'O':1.52,'N':1.55,'S':1.80}
    binder=[a for a in m['D'].get_atoms() if a.element in rad]
    glycans=[a for ch in 'GHI' for a in m[ch].get_atoms() if a.element in rad]
    for x,y in zip(m['D'].get_atoms(),plain['D'].get_atoms()):
        assert x.name==y.name and np.array_equal(x.coord,y.coord)
    for x,y in zip('ABC','GHI'):
        assert len(m[x])==180 and len(m['D'])==80
        for i,(a,b) in enumerate(zip(m[x],plain[x])):
            for atom in a:
                if i==61 and atom.name in ['CG','OD1','ND2']:continue
                assert np.array_equal(atom.coord,b[atom.name].coord)
        d=np.linalg.norm(list(m[x])[61]['ND2'].coord-list(m[y])[0]['C1'].coord)
        assert 1.2<d<1.65
    db=cdist([a.coord for a in glycans],[a.coord for a in binder])
    ov=np.array([rad[a.element] for a in glycans])[:,None]+np.array([rad[a.element] for a in binder])[None,:]-db
    assert not np.any(ov>.60)
    rows.append(dict(seed=n,interface_chain=c,samples=len(att),target_compatible=len(target_ok),without_binder_severe_overlap=len(allowed),
                     binder_collision_among_target_compatible=sum(x['binder_clashes']>0 for x in target_ok),
                     complex_type_without_collision=len(complex_ok),all_sites_example_closest_binder_A=float(db.min()),
                     template_counts=dict(collections.Counter(x['template'] for x in allowed))))
passed=all(x['complex_type_without_collision']>0 for x in rows)
(r/'decision.json').write_text(json.dumps(dict(official_reagent_glycosylation='not disclosed in public sources checked',
    seeds=rows,decision='add as exploratory draft candidate' if passed else 'retain as reserve pending construct or complex-type glycan validation',
    inclusion_gate='construct unknown: require at least one compatible extended complex-type glycan on the interface-proximal N133 in each seed; compatible representative all three sites',thresh_vdw_overlap_A=0.60),indent=2))
lines=['# alt80 的 N133 显式糖链复核','',
'官网确认 Leu72–Leu251、N 端 His-tag 和参考结构 2RE9。没有找到主办方公开的实验试剂货号、表达系统或 N133 占据率。2RE9 在大肠杆菌表达，只能说明参考结构的来源。公开糖基化研究和商业同范围构建也不能辨认本届赛事的试剂。',
'官方赛题 https://aiprotein.sjtu.edu.cn/targets 。2RE9 https://www.rcsb.org/structure/2RE9 。',
'使用 4BYH、3SGK、5FJI、6ZR4 晶体中的 ASN–GlcNAc 共价链接及已解析糖链。在各个种子对三聚体的三个 N133 位点分别嫁接。复用实验结构糖环和键长，扫描连接扭角。必要时在保持骨架不动的条件下扫描 ASN 侧链，排除明显原子重叠。每个种子保存三位点联合代表 PDB。检查非氢原子的范德华重叠大于 0.60 Å，排除附件的共价邻域。',
'','|种子|界面邻近链|采样|靶点相容|另与 binder 无严重重叠|扩展复杂糖链可行|联合代表最近糖链–binder Å|','|---|---|---:|---:|---:|---:|---:|']
for x in rows:lines.append(f"|{x['seed']}|{x['interface_chain']}|{x['samples']}|{x['target_compatible']}|{x['without_binder_severe_overlap']}|{x['complex_type_without_collision']}|{x['all_sites_example_closest_binder_A']:.2f}|")
lines+=['','采样是固定 binder 姿态下的立体可容纳性检查。计数取决于模板和扭角网格，不能解释为概率。不包含热力学权重、真实糖基化占据率、完整糖型分布或糖基化条件下的亲和力测量。',
'结论：'+('可加入内部三条候选草稿，复杂型和高甘露糖形态均仍有湿实验不确定性。' if passed else '保留 alt80 为待核实备选。三位点显式模型证明存在可容纳的 N133 糖链构象；未知构建下，扩展复杂糖链覆盖仍不足以解除预警。原两条候选继续作为提交草稿。')]
(r/'REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
files=[r/'REPORT.md',r/'decision.json',r/'clash-panel-expanded.json',r/'template-inventory.json']+sorted(r.glob('expanded-seed*'))+[r/(x+'.pdb') for x in ['4BYH','3SGK','5FJI','6ZR4']]
(r/'SHA256SUMS').write_text(''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.name+'\n' for f in files))
subprocess.run(['sha256sum','--check','--quiet','SHA256SUMS'],cwd=r,check=True)
print('\n'.join(lines))

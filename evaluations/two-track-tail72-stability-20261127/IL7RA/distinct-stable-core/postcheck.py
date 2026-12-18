import json
import re
import subprocess
import sys
from pathlib import Path
import numpy as np
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.spatial.distance import cdist
import common as c

work=Path(sys.argv[1]).resolve()
out=work/'properties'
out.mkdir(exist_ok=True)
judgment=c.read(work/'decisions.json')
track=judgment['track'] if 'track' in judgment else sys.argv[2]
qualified=judgment['qualified']
seeds=[int(x) for x in judgment.get('property_seeds',c.plan['holdout_seeds'])]
rows=[]
seqs={}
if qualified:
    seqs=c.read(work/'inference/inputs/sequences.json')
for item in qualified:
    cid=item['id']
    private=out/cid
    private.mkdir(exist_ok=True)
    sources={n:str((work/'inference'/f'seed{n}'/cid/'model.pdb').resolve()) for n in seeds}
    for model in sources.values():
        assert Path(model).is_file()
    if track=='TL1A':
        template=c.evaluations/'tl1a-rfd4-comparison-20261125/fixed_2'
        code=(template/'graft.py').read_text().replace('[46,54]',repr(seeds))
        code=re.sub(r'(?m)^    source=Path\(.*$', '    source=Path('+repr(sources)+'[seed])',code)
        for structure in ('4BYH','3SGK','5FJI','6ZR4'):
            p=private/(structure+'.pdb')
            if not p.exists():p.symlink_to((template/p.name).resolve())
    else:
        template=c.evaluations/'il7ra-holdout-20261125/risk/il7_long_design_7_1/graft54.py'
        code=template.read_text().replace("out=r/'ESM54-N182'","out=r/'N182'").replace(
            'for seed in [54]:',f'for seed in {seeds!r}:')
        code=re.sub(r'(?m)^ f=Path\(.*$', ' f=Path('+repr(sources)+'[seed])',code)
        code=code.replace("len(b) in (91,93)","40<=len(b)<=100")
    (private/'graft.py').write_text(code)
    with (private/'graft.log').open('a') as log:
        proc=subprocess.run([sys.executable,str(private/'graft.py')],cwd=private,
                            stdout=log,stderr=subprocess.STDOUT)
    checks=[]
    for n in seeds:
        model=c.load_model(Path(sources[n]))
        side=np.array([atom.coord for atom in model['D'].get_atoms() if atom.element not in ('H','D')])
        if track=='TL1A':
            joint=private/f'expanded-seed{n}-joint.json'
            report=c.read(joint) if joint.is_file() else {}
            representatives=report.get('representatives',{})
            okay=set(representatives)==set('ABC') and all(a['binder_clashes']==a['target_clashes']==0 for a in representatives.values())
            tag_d={ch:float(np.linalg.norm(side-list(model[ch])[0]['N'].coord,axis=1).min()) for ch in 'ABC'}
            glyco_delta={}
            for uniprot in (133,229):
                index=uniprot-72
                glyco_delta[str(uniprot)]={ch:float(np.linalg.norm(
                    side-list(model[ch])[index]['ND2'].coord,axis=1).min())
                    for ch in 'ABC' if 'ND2' in list(model[ch])[index]}
            near_other=[f'N229:{ch}' for ch,d in glyco_delta['229'].items() if d<10.0]
        else:
            path=private/'N182/summary.json'
            report=next((p for p in c.read(path) if p['seed']==n),{}) if path.is_file() else {}
            okay=report.get('target_and_binder_compatible',0)>0
            tag_d={'A':float(np.linalg.norm(side-list(model['A'])[-1]['C'].coord,axis=1).min())}
            known=c.read(c.evaluations/'two-track-motif-epitope-20261125/IL7RA/alt-audit.json')['protected_glyco_positions_uniprot']
            glyco_delta={}
            for uni in known:
                res=list(model['A'])[int(uni)-21]
                if 'ND2' in res:
                    glyco_delta[uni]=float(np.linalg.norm(side-res['ND2'].coord,axis=1).min())
            near_other=[k for k,v in glyco_delta.items() if str(k)!='182' and v<10.0]
        checks.append(dict(seed=n,glycan_compatible=bool(okay),glycan_summary=report,
                           glycan_site_min_distance_A=glyco_delta,other_close_glycosites=near_other,
                           tag_attachment_anchor_distance_A=tag_d,tag_measure_is_geometry_proxy=True))
    sequence=seqs[cid]
    pa=ProteinAnalysis(sequence)
    rows.append(dict(id=cid,lanes=item['lanes'],graft_exit_code=proc.returncode,checks=checks,
                    eligible_to_screen_novelty=proc.returncode==0 and all(x['glycan_compatible'] and not x['other_close_glycosites'] for x in checks),
                    new_binder_sequons=[z.start()+1 for z in re.finditer('N[^P][ST]',sequence)],
                    net_charge_pH7_4=pa.charge_at_pH(7.4),calculated_instability=pa.instability_index()))
c.dump(out/'summary.json',rows)
promotable=[x['id'] for x in rows if x['eligible_to_screen_novelty']]
if promotable:
    query=out/'novelty-input.fasta'
    query.write_text(''.join(f'>{i}\n{seqs[i]}\n' for i in promotable))
    cmd=[sys.executable,str(c.previous/'novelty/preflight_candidates.py'),'--track',track,'--input',str(query),
         '--output-name',f'tail72-stability-distinct-{track.lower()}-{work.name}',
         '--draft-version',judgment.get('novelty_draft_version','20261126_v10')]
    with (out/'novelty.log').open('a') as log:
        subprocess.run(cmd,cwd=c.project,stdout=log,stderr=subprocess.STDOUT,check=True)
print(json.dumps(dict(track=track,paired_property_candidates=len(rows),sent_to_novelty=promotable)))

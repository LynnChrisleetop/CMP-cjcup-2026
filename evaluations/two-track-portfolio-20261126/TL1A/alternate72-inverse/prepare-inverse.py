from pathlib import Path
import csv,hashlib,json,os,re,sys,subprocess
from Bio.PDB import PDBIO,PDBParser
from Bio.SeqUtils import seq1,seq3

w=Path(__file__).resolve().parent
project=w.parents[3]
plan=json.loads((w/'plan.json').read_text())
source=project/plan['source']
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert digest(source)==plan['sha256']
m=PDBParser(QUIET=True).get_structure('input',source)[0]
for a in list(m.get_atoms()):
    if a.element in ('H','D'):
        a.parent.detach_child(a.id)
def save(m,path):
    io=PDBIO()
    io.set_structure(m)
    io.save(str(path))
backbone=w/'input.pdb'
save(m,backbone)
freeze=set(plan['immutable_contacts_and_clash_positions'])
pinned=''.join(seq1(r.resname) for r in m['D'])
def match(s):
    return all(s[i-1]==pinned[i-1] for i in freeze)
f=w/'fixed.jsonl'
f.write_text(json.dumps({'input':{**{ch:[] for ch in 'ABC'},'D':sorted(freeze)}})+'\n')
known={x['sequence'] for x in csv.DictReader((project/'registry/candidates.tsv').open(),delimiter='\t')}|{pinned}
t=project.parents[2]/'opt/cjcup-toolkit-v14'
cmd=[str(t/'modern-reuse-env/bin/python'),'-u',str(t/'ProteinMPNN/protein_mpnn_run.py'),
     '--pdb_path',str(backbone),'--pdb_path_chains','D','--fixed_positions_jsonl',str(f),'--out_folder',str(w/'inverse'),
     '--num_seq_per_target',str(plan['samples']),'--sampling_temp',str(plan['temperature']),'--batch_size','4',
     '--use_soluble_model','--model_name','v_48_020','--omit_AAs','C','--seed',str(plan['seed'])]
with (w/'inverse.log').open('w') as log:
    subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,
                   env={**os.environ,'CUDA_VISIBLE_DEVICES':'','OMP_NUM_THREADS':'4'})
lines=(w/'inverse/seqs/input.fa').read_text().splitlines()
qual=[]
for header,text in zip(lines[2::2],lines[3::2]):
    seq=text.split('/')[-1]
    score=re.search(r'(?<!global_)score=([0-9.]+)',header)
    if len(seq)!=len(pinned) or not score or not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{72}',seq):continue
    assert match(seq),'fixed interface mismatch'
    if seq in known or 'C' in seq or re.search(r'N[^P][ST]',seq):continue
    qual.append((float(score.group(1)),seq))
records=[]
if qual:
    score,s=min(qual)
    for r,a in zip(m['D'],s):
        if r.id[1] not in freeze:
            r.resname=seq3(a).upper()
            for atom in list(r):
                if atom.name not in ('N','CA','C','O'):r.detach_child(atom.name)
    dst=w/'design-reference-only.pdb'
    save(m,dst)
    records=[dict(id='tl_portfolio_alternate72_solublempnn_fixedinterface',source=str(dst.relative_to(project)),
            binder_chain='D',design_reference_sha256=digest(dst),sequence=s,sequence_sha256=hashlib.sha256(s.encode()).hexdigest(),
            fixed_positions=sorted(freeze),changed_noncontact_positions=[i for i,(x,y) in enumerate(zip(s,pinned),1) if x!=y],
            inverse_score=score,reference_only=True)]
def obj(filename,data):
    (w/filename).write_text(json.dumps(data,indent=2)+'\n')
obj('selected.json',records)
obj('inference-panel.json',[dict(x,source=str(project/x['source'])) for x in records])
obj('stage-counts.json',dict(reused_geometry_references=1,unchanged_native_interface_positions=len(freeze),
           inverse_raw_samples=(len(lines)-2)//2,inverse_unique_qualifying=len({s for _,s in qual}),selected=len(records)))
print((w/'stage-counts.json').read_text())

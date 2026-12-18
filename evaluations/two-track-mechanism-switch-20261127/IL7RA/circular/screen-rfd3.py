from pathlib import Path
import gzip,hashlib,json,os,re,subprocess
import numpy as np
from Bio.PDB import PDBIO,Model,MMCIFParser
from Bio.SeqUtils import seq3
from portfolio_geometry import r,ev,cal,load,seq,read,save,sha,similarity,ca,audit,official,glycan

tool=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14')
plan=read(r/'generation-inputs.json')['cross_domain']
zones,core=plan['zones_uniprot'],plan['alignment_core_uniprot']
previous=ev/'two-track-portfolio-20261126/IL7RA'
refs={i:ca(load(cal/f'IL7RA-surface/inference/seed62/{i}/model.pdb')['D'])
      for i in ('il7_long_design_7_1','il7_boltz_independent_design_3_0')}
for x in read(previous/'archival-audit.json'):
    if x['geometry_pass']:
        refs[x['family']]=ca(load(x['source'])['D'])
for old in (previous/'panel.json',previous/'orientation/panel.json'):
    for x in read(old):
        refs[x['id']]=ca(load(x['source'])['D'])
def dump_model(m,path):
    io=PDBIO()
    io.set_structure(m)
    io.save(str(path))

def canonical(raw):
    with gzip.open(raw,'rt') as f:
        m=MMCIFParser(QUIET=True).get_structure('x',f)[0]
    receptor=[c for c in m if len(c)==219 and seq(c)==official]
    binder=[c for c in m if 40<=len(c)<=100]
    assert len(receptor)==len(binder)==1,[(c.id,len(c)) for c in m]
    fixed=receptor[0].copy()
    designed=binder[0].copy()
    for c,i in [(fixed,'A'),(designed,'D')]:
        c.detach_parent()
        c.id=i
        for n,residue in enumerate(c,1):
            # RFD3 writes contiguous numbering for separate chains.
            assert residue.id[1]==n,(c.id,residue.id)
    out=Model.Model(0)
    out.add(fixed);out.add(designed)
    return out

def run_inverse(model, tag, out, path, raw):
    dest=r/'inverse'/tag
    dest.mkdir(parents=True,exist_ok=True)
    cmd=[str(tool/'modern-reuse-env/bin/python'),'-u',str(tool/'ProteinMPNN/protein_mpnn_run.py'),
         '--pdb_path',str(path),'--pdb_path_chains','D','--out_folder',str(dest),
         '--num_seq_per_target','2','--sampling_temp','0.18','--batch_size','2','--use_soluble_model',
         '--model_name','v_48_020','--omit_AAs','C','--seed','9410']
    fa=dest/'seqs'/(path.stem+'.fa')
    if not fa.exists():
        with (dest/'mpnn.log').open('w') as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,
                           env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='4'))
    lines=fa.read_text().splitlines()
    for idx,(meta,line) in enumerate(zip(lines[2::2],lines[3::2])):
        a=line.split('/')[-1]
        if len(a)!=len(model['D']) or set(a)-set('ACDEFGHIKLMNPQRSTVWY'):
            continue
        if any(q['sequence']==a for q in out):continue
        mid=f'il7ra_switch_cp_{tag}_{idx}'
        m=model.copy()
        for residue,one in zip(m['D'],a):
            residue.resname=seq3(one).upper()
            for atom in list(residue):
                if atom.name not in {'N','CA','C','O'}:
                    residue.detach_child(atom.name)
        f=dest/f'{mid}.pdb'
        dump_model(m,f)
        assert seq(load(f)['D'])==a
        score=re.search(r'(?<!global_)score=([0-9.]+)',meta)
        out.append(dict(id=mid,sequence=a,source=str(f),source_sha256=sha(f),
                        group='cross_domain',family=tag,cohort='cross_domain',groups=zones,
                        sequence_sha256=hashlib.sha256(a.encode()).hexdigest(),binder_chain='D',own_design=True,
                        alignment_core_uniprot=core,raw_backbone=str(path),source_raw=str(raw),
                        inverse_score=float(score.group(1)) if score else None))

target=load(r/'target-A.pdb')['A']
original=load(r.parent/'coordinates/cross_76_1.pdb')
rcoord=r/'coordinates'
rcoord.mkdir(exist_ok=True)
rows=[]; seqs=[]
for raw in sorted((r/'raw').glob('design_cycle_*_model_0.cif.gz')):
    tag=raw.name.removeprefix('design_').removesuffix('_model_0.cif.gz')
    m=canonical(raw)
    path=rcoord/f'{tag}.pdb'
    dump_model(m,path)
    rotation,move=glycan.fit(ca(m['A']),ca(target))
    delta=ca(m['A'])@rotation+move-ca(target)
    target_rms=float(np.sqrt(np.mean(np.sum(delta*delta,axis=1))))
    g=audit(path,'D',zones,core)
    if target_rms>.50:g['geometry_pass']=False
    loop=len(m['D'])-76
    assert loop in (2,3)
    rr,tt=glycan.fit(ca(m['A']),ca(original['A']))
    old_baseline=ca(original['D'])[np.r_[40:76,0:40]]
    mapped=ca(m['D'])[np.r_[0:36,36+loop:76+loop]]@rr+tt
    delta=old_baseline-mapped
    fixed_rms=float(np.sqrt(np.mean(np.sum(delta*delta,axis=1))))
    if fixed_rms>.50:g['geometry_pass']=False
    ca_seq=np.stack([residue['C'].coord for residue in m['D']])
    ca_next=np.stack([residue['N'].coord for residue in m['D']])
    gap=float(np.linalg.norm(ca_seq[:-1]-ca_next[1:],axis=-1).max())
    if gap>1.8:g['geometry_pass']=False
    ref_match={}
    if g['geometry_pass']:
        ref_match={i:similarity(ca(m['D']),a) for i,a in refs.items()}
    dupe=sorted(i for i,q in ref_match.items() if q['aligned_fraction']>=.80 and q['rmsd_A'] is not None and q['rmsd_A']<=2)
    out=dict(tag=tag,raw_path=str(raw),raw_sha256=sha(raw),reference=str(path),target_CA_RMSD_A=target_rms,max_peptide_CN_A=gap,
             old_fixed_backbone_RMSD_A=fixed_rms,linker_length=loop,archive_fold_matches=dupe,comparisons=ref_match,**g)
    rows.append(out)
    if not g['geometry_pass'] or dupe:continue
    run_inverse(m,tag,seqs,path,raw)
save(r/'raw-geometry.json',rows)
save(r/'inverse-proposals.json',seqs)
print(len(rows),'scaffolds',sum(x['geometry_pass'] for x in rows),'pass',len(seqs),'sequence proposals')

from pathlib import Path
import json,subprocess,sys,hashlib
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
r=Path(__file__).resolve().parent;p=r.parents[2];runs=p/'runs/TL1A'
out=r/'ipsae';out.mkdir(exist_ok=True)
ids=json.loads((r/'sequences.json').read_text())
sources=[]
for name in ['af2-standard-msa-v11-20261118','af2-standard-fulltarget-v11-20261118']:
 for sid in ids:
  d=runs/name/sid
  if not (d/'results.json').exists():continue
  for rec in json.loads((d/'results.json').read_text()):
   stem=rec['model'];dest=out/name/sid/stem;dest.mkdir(parents=True,exist_ok=True)
   data=np.load(d/(stem+'.npz'));lines=(d/(stem+'.pdb')).read_text()
   (dest/'model.pdb').write_text(lines)
   (dest/'confidence.json').write_text(json.dumps({'pae':data['pae_angstrom'].tolist(),'plddt':data['plddt'].tolist(),'iptm':rec['global_iptm']}))
   sources.append(dict(engine='AF2',target_length=180 if 'fulltarget' in name else 164,id=sid,replicate=stem,folder=str(dest),binder='E',source=str(d/stem)))
ofnames=['of3-design2_0-interface-v8-20261118','of3-design2_0-v8-confirm-20261118','of3-design2_0-stability-v9-20261118','of3-design2_0-v9-confirm-20261118','of3-design2_0-loop2-v10-20261118','of3-design2_0-loop2-v10-confirm-20261118','of3-design2_0-loop2-v10-followup-20261118','of3-design2_0-loop2-v10-followup-confirm-20261118','of3-design2_0-interface-v11-holdout-20261118','of3-design2_0-interface-v11-position57-20261118','of3-design2_0-interface-v11-Q-confirm-20261118','of3-design2_0-interface-v11-R-confirm-20261118','of3-fulltarget-v11-20261118']
seen=set()
for name in ofnames:
 for mf in (runs/name).glob('*.manifest.json'):
  sid=mf.name.replace('.manifest.json','')
  if sid not in ids:continue
  man=json.loads(mf.read_text());root=Path(man['output_dir'])
  for sample in man['samples']:
   targetlen=180 if 'fulltarget' in name else 164
   key=(sid,sample['seed'],targetlen)
   if key in seen:continue
   seen.add(key)
   dest=out/name/sid/('seed'+str(sample['seed']));dest.mkdir(parents=True,exist_ok=True)
   maps=json.loads((root/sample['mapping']).read_text());conf=json.loads((root/sample['confidence']).read_text())
   cif=MMCIF2Dict(str(root/sample['structure']));atoms=maps['atoms']
   assert len(atoms)==len(cif['_atom_site.id'])==len(conf['plddt'])
   ca=[a for a in atoms if a['atom_name']=='CA']
   tokenorder=[a['token_index'] for a in ca]
   assert len(set(tokenorder))==targetlen*3+80==len(ca)
   assert [sum(a['chain_id']==ch for a in ca) for ch in 'ABCD']==[targetlen]*3+[80]
   lines=[]
   for i,a in enumerate(atoms):
    assert cif['_atom_site.label_atom_id'][i]==a['atom_name']
    assert cif['_atom_site.label_asym_id'][i]==a['chain_id']
    assert int(cif['_atom_site.label_seq_id'][i])==a['residue_number']
    xyz=[float(cif['_atom_site.'+k][i]) for k in ['Cartn_x','Cartn_y','Cartn_z']]
    atomname=(' '+a['atom_name']).ljust(4);resname=cif['_atom_site.label_comp_id'][i]
    lines.append(f"ATOM  {i+1:5d} {atomname} {resname:3s} {a['chain_id']}{a['residue_number']:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1.:6.2f}{conf['plddt'][i]:6.2f}          {a['element']:>2s}\n")
   (dest/'model.pdb').write_text(''.join(lines)+'END\n')
   pae=np.asarray(conf['pae'])[np.ix_(tokenorder,tokenorder)]
   (dest/'confidence.json').write_text(json.dumps({'pae':pae.tolist(),'plddt':[conf['plddt'][a['atom_index']] for a in ca]}))
   sources.append(dict(engine='OF3',target_length=targetlen,id=sid,replicate='seed'+str(sample['seed']),folder=str(dest),binder='D',source=str(root/sample['structure']),adapter='PDB coordinate serialization to 0.001 A; PAE mapped by CA token_index preserving directions; CA pLDDT. Native ipTM omitted, scorer sentinel -1 must not be reported as measured.'))
rows=[]
for entry in sources:
 d=Path(entry['folder'])
 for cutoff in [10,15]:
  result=d/f'model_{cutoff}_{cutoff}.txt'
  if not result.exists():
   with (d/f'run-{cutoff}.log').open('w') as f:subprocess.run([sys.executable,str(r/'sources/ipsae-pinned.py'),str(d/'confidence.json'),str(d/'model.pdb'),str(cutoff),str(cutoff)],stdout=f,stderr=subprocess.STDOUT,check=True)
  lines=result.read_text().splitlines()
  for line in lines:
   cols=line.split()
   if len(cols)>6 and entry['binder'] in cols[:2] and cols[4] in ['max','asym']:
    rows.append({**entry,'cutoff':cutoff,'chain1':cols[0],'chain2':cols[1],'direction_type':cols[4],'ipSAE':float(cols[5]),'raw_line':line})
(out/'source-index.json').write_text(json.dumps(sources,indent=2))
(out/'binder-pair-scores.json').write_text(json.dumps(rows,indent=2))
print('COMPLETE',len(sources),'structures',len(rows),'pair scores',flush=True)

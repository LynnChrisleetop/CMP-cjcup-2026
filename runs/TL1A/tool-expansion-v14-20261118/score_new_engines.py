
from pathlib import Path
import argparse,json,subprocess,sys,hashlib
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path(__file__).resolve().parent);p.add_argument('--esm-root',type=Path);p.add_argument('--scorer',type=Path);a=p.parse_args()
r=a.root;panel=json.loads((r/'panel.json').read_text());rows=[]
scorer=a.scorer or r.parent/'diversity-v13-20261118/sources/ipsae-pinned.py'
def pdb_line(i,name,res,ch,n,xyz,conf,element):
 return f"ATOM  {i+1:5d} {(' '+name).ljust(4)} {res:3s} {ch}{n:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1.:6.2f}{conf:6.2f}          {element:>2s}\n"
for engine in ['Mol-1','ESMFold2']:
 for sid,seq in panel['binders'].items():
  lines=[];chains=[];aa=[];ca_plddt=[];ca_xyz=[];audit={}
  if engine=='Mol-1':
   root=r/'mol1-pae'/sid
   files=list(root.rglob('*_full_data_sample_0.json'))
   if len(files)!=1:continue
   full=files[0];stem=full.name.replace('_full_data_sample_0.json','')
   cif=full.with_name(stem+'_sample_0.cif')
   summary=full.with_name(stem+'_summary_confidence_sample_0.json')
   assert cif.exists() and summary.exists()
   f=json.loads(full.read_text());c=MMCIF2Dict(str(cif));native=json.loads(summary.read_text())
   names=c['_atom_site.label_atom_id'];ch=c['_atom_site.label_asym_id'];res=c['_atom_site.label_comp_id'];nums=list(map(int,c['_atom_site.label_seq_id']))
   xyz=np.array([[float(c['_atom_site.'+k][i]) for k in ['Cartn_x','Cartn_y','Cartn_z']] for i in range(len(names))])
   b=np.array(c['_atom_site.B_iso_or_equiv'],float);at=np.array(f['atom_to_token_idx'],int);ta=np.array(f['token_asym_id'],int)
   assert len(names)==len(at)==len(f['atom_plddt'])
   assert np.max(np.abs(b-np.array(f['atom_plddt'])*100))<=0.52
   ca=[i for i,n in enumerate(names) if n=='CA'];order=at[ca]
   assert len(ca)==len(set(order))==620 and set(order)==set(range(620))
   for chain in set(ch):
    assert len(set(ta[at[[i for i,x in enumerate(ch) if x==chain]]]))==1
   assert len(set(ta[order]))==4
   pae=np.array(f['token_pair_pae'])[np.ix_(order,order)]
   for i in range(len(names)):lines.append(pdb_line(i,names[i],res[i],ch[i],nums[i],xyz[i],b[i],c['_atom_site.type_symbol'][i]))
   chains=[ch[i] for i in ca];aa=[seq1(res[i]) for i in ca];ca_plddt=b[ca];ca_xyz=xyz[ca]
   audit={'source':str(cif),'PAE_mapping':'CA atom_to_token_idx permutation; directed PAE retained','CA_pLDDT':'native CIF B-factor, checked against rounded atom_plddt*100','native_summary':native}
  else:
   root=(a.esm_root or r)/'esmfold2'/sid
   if not (root/'COMPLETE').exists():continue
   m=json.loads((root/'mapping.json').read_text());data=np.load(root/'confidence.npz');xyz=np.load(root/'atom_positions.npy')
   tokpl=np.array(m['token_plddt'],float);assert tokpl.min()>=0 and tokpl.max()<=1.001
   pae=data['pae'];counter={};idx=0
   assert len(m['token_sequence'])==len(tokpl)==620
   for ti,(start,end) in enumerate(m['token_to_atoms']):
    chain=m['chain_lookup'][str(m['token_chain_id'][ti])];counter[chain]=counter.get(chain,0)+1;n=counter[chain]
    res=m['token_sequence'][ti];names=m['atom_names'][start:end];assert names.count('CA')==1
    ci=start+names.index('CA');ca_xyz.append(xyz[ci]);ca_plddt.append(tokpl[ti]*100);chains.append(chain);aa.append(seq1(res))
    for ai in range(start,end):
     lines.append(pdb_line(idx,m['atom_names'][ai],res,chain,n,xyz[ai],tokpl[ti]*100,m['atom_elements'][ai]));idx+=1
   c=MMCIF2Dict(str(root/'model.cif'))
   assert len(c['_atom_site.id'])==len(xyz)
   assert c['_atom_site.label_atom_id']==m['atom_names']
   cifxyz=np.array([[float(c['_atom_site.'+k][i]) for k in ['Cartn_x','Cartn_y','Cartn_z']] for i in range(len(xyz))])
   assert np.max(np.abs(cifxyz-xyz))<0.002
   audit={'source':str(root/'model.cif'),'PAE_mapping':'native token order; MolecularComplex token-to-atom ranges audited against CIF','CA_pLDDT':'native token pLDDT*100','native_summary':json.loads((root/'metrics.json').read_text())}
  assert pae.shape==(620,620) and np.isfinite(pae).all()
  assert np.isfinite(ca_xyz).all() and np.isfinite(ca_plddt).all()
  seqs={c:''.join(x for x,ch in zip(aa,chains) if ch==c) for c in dict.fromkeys(chains)}
  assert sorted(map(len,seqs.values()))==[80,180,180,180]
  binder=[c for c,s in seqs.items() if s==seq];assert len(binder)==1
  binder=binder[0];assert all(s==panel['target'] for c,s in seqs.items() if c!=binder)
  dest=r/'ipsae-new'/engine/sid;dest.mkdir(parents=True,exist_ok=True)
  (dest/'model.pdb').write_text(''.join(lines)+'END\n')
  (dest/'confidence.json').write_text(json.dumps({'pae':pae.tolist(),'plddt':list(map(float,ca_plddt))}))
  audit.update(chain_lengths={k:len(v) for k,v in seqs.items()},binder_chain=binder,sequence_match=True,scorer_sha256=hashlib.sha256(scorer.read_bytes()).hexdigest())
  (dest/'mapping-audit.json').write_text(json.dumps(audit,indent=2))
  rec={'engine':engine,'id':sid,'binder_chain':binder,'binder_pLDDT':float(np.mean([v for ch,v in zip(chains,ca_plddt) if ch==binder]))}
  for cutoff in [10,15]:
   with (dest/f'score-{cutoff}.log').open('w') as log:
    subprocess.run([sys.executable,str(scorer),str(dest/'confidence.json'),str(dest/'model.pdb'),str(cutoff),str(cutoff)],check=True,stdout=log,stderr=subprocess.STDOUT)
   values=[]
   for line in (dest/f'model_{cutoff}_{cutoff}.txt').read_text().splitlines():
    c=line.split()
    if len(c)>6 and binder in c[:2] and c[4]=='max':values.append({'pair':c[:2],'ipSAE':float(c[5])})
   assert values
   rec[f'ipSAE_{cutoff}_max_binder_pair']=max(x['ipSAE'] for x in values);rec[f'pairs_{cutoff}']=values
  rows.append(rec)
(r/'new-engine-scores.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))

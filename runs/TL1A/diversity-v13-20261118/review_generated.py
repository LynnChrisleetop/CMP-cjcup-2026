from pathlib import Path
import json,itertools
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent
target=(r.parent/'af2-diversity-v13-20261118/target.fasta').read_text().splitlines()[1][16:]
oldcore={13,14,15,16,24,25,27,33,35,36,37,38,69,71,72,73,74,100,101,103,104,105,106,120,122,150,151,152,153,154,156}
def rmsd(a,b):
 a=a-a.mean(0);b=b-b.mean(0);u,_,vt=np.linalg.svd(a.T@b);q=np.eye(3);q[-1,-1]=np.linalg.det(u@vt)
 return float(np.sqrt(np.mean(np.sum((a@u@q@vt-b)**2,axis=1))))
results=[]
for arm in json.loads((r/'arms.json').read_text()):
 ar=r/arm['name'];ref={}
 for line in (ar/'target_ABC.pdb').read_text().splitlines():
  if line.startswith('ATOM') and line[12:16].strip()=='CA':ref.setdefault(line[21],[]).append([float(line[30:38]),float(line[38:46]),float(line[46:54])])
 for stage in ['intermediate_designs','intermediate_designs_inverse_folded']:
  for p in sorted((ar/'outputs'/stage).glob('*.cif')):
   if not p.with_suffix('.npz').exists():continue
   d=MMCIF2Dict(str(p));names=d['_atom_site.label_atom_id'];n=len(names);atomchains=d['_atom_site.label_asym_id'];resnums=list(map(int,d['_atom_site.label_seq_id']))
   xyz=np.array([[float(d['_atom_site.Cartn_'+axis][i]) for axis in 'xyz'] for i in range(n)])
   ci=[i for i,a in enumerate(names) if a=='CA'];ca=xyz[ci];chains=np.array([atomchains[i] for i in ci]);rn=[d['_atom_site.label_comp_id'][i] for i in ci]
   m=np.load(p.with_suffix('.npz'));mask=m['design_mask'].astype(bool);assert len(mask)==len(ca)
   bc=sorted(set(chains[mask]));assert len(bc)==1;bc=bc[0];tc=sorted(set(chains)-{bc});assert len(tc)==3
   seqs={c:''.join(seq1(a) for a,ch in zip(rn,chains) if ch==c) for c in set(chains)}
   assert all(seqs[c]==target for c in tc) and len(seqs[bc])==arm['length']
   assert all((c==bc)==bool(b) for c,b in zip(chains,mask))
   scores=[]
   for perm in itertools.permutations('ABC'):
    scores.append((rmsd(np.concatenate([ca[chains==c] for c in tc]),np.concatenate([np.array(ref[c]) for c in perm])),dict(zip(tc,perm))))
   best=min(scores,key=lambda x:x[0]);chainmap={**best[1],bc:'D'}
   bi=[i for i in range(n) if atomchains[i]==bc and d['_atom_site.type_symbol'][i]!='H' and np.linalg.norm(xyz[i])>1e-6]
   ti=[i for i in range(n) if atomchains[i] in tc and d['_atom_site.type_symbol'][i]!='H' and np.linalg.norm(xyz[i])>1e-6]
   hd=np.linalg.norm(xyz[bi][:,None]-xyz[ti][None,:],axis=-1)
   bb=[i for i in bi if names[i] in ['N','CA','C','O']];tb=[i for i in ti if names[i] in ['N','CA','C','O']]
   bbd=np.linalg.norm(xyz[bb][:,None]-xyz[tb][None,:],axis=-1);dist=np.linalg.norm(ca[mask][:,None]-ca[~mask][None,:],axis=-1)
   # Residue positions are based on enumerated target CA order, not possibly shifted CIF IDs.
   idxmap={c:{resnums[i]:j+1 for j,i in enumerate([k for k in ci if atomchains[k]==c])} for c in tc}
   ep={idxmap[atomchains[ti[j]]][resnums[ti[j]]] for j in np.flatnonzero((hd<5).any(axis=0))}
   binding=m['binding_type'] if 'binding_type' in m else np.zeros(len(ca))
   hotspots=[{'chain':str(chains[j]),'resnum':resnums[ci[j]],'min_binder_CA_A':float(np.linalg.norm(ca[mask]-ca[j],axis=1).min())} for j in np.flatnonzero(binding==1)]
   sid={'fourhelix96':'fh96','alternate80':'alt80','fourhelix96_loops':'fhl96'}[arm['name']]+'_'+p.stem
   dest=ar/'review-pdb'/stage;dest.mkdir(parents=True,exist_ok=True)
   lines=[];binderlines=[];serial=0
   for ch in tc+[bc]:
    selected=[i for i in range(n) if atomchains[i]==ch and d['_atom_site.type_symbol'][i]!='H' and np.linalg.norm(xyz[i])>1e-6]
    ids={resnums[i]:j+1 for j,i in enumerate([k for k in ci if atomchains[k]==ch])}
    for i in selected:
     serial+=1;x,y,z=xyz[i];an=(' '+names[i]).ljust(4)
     line=f"ATOM  {serial:5d} {an} {d['_atom_site.label_comp_id'][i]:3s} {chainmap[ch]}{ids[resnums[i]]:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}          {d['_atom_site.type_symbol'][i]:>2s}\n"
     lines.append(line)
     if ch==bc:binderlines.append(line)
    lines.append('TER\n')
   (dest/(sid+'.pdb')).write_text(''.join(lines)+'END\n')
   (dest/(sid+'.binder.pdb')).write_text(''.join(binderlines)+'END\n')
   geometry=best[0]<=.5 and dist.min()>=3 and not (bbd<1.5).any() and (dist<10).sum()>=10
   results.append({'id':sid,'arm':arm['name'],'stage':stage,'source':str(p),'binder_sequence':seqs[bc],'binder_length':len(seqs[bc]),'target_sequences_exact':True,'target_trimer_CA_RMSD_A':best[0],'output_target_to_input_chain':best[1],'min_interface_CA_A':float(dist.min()),'interface_CA_pairs_under10A':int((dist<10).sum()),'interface_backbone_pairs_under1_5A':int((bbd<1.5).sum()),'interface_heavy_pairs_under1_5A':int((hd<1.5).sum()),'sidechain_scope':'nonzero atoms only; IFold missing sidechains not evaluated','epitope_scope':('partial atoms only; do not infer orthogonality from inverse-folded coordinates' if stage=='intermediate_designs_inverse_folded' else 'generated full-atom model; independent full-atom prediction still required'),'binder_zero_coordinate_atoms':int(sum(atomchains[i]==bc and np.linalg.norm(xyz[i])<=1e-6 for i in range(n))),'positive_hotspots':hotspots,'negative_annotation_count':int((binding==2).sum()),'epitope_core_positions':sorted(ep),'old_epitope_position_jaccard':len(ep&oldcore)/len(ep|oldcore) if ep|oldcore else None,'geometry_triage_pass':bool(geometry),'complex_pdb':str(dest/(sid+'.pdb')),'binder_pdb':str(dest/(sid+'.binder.pdb')),'qualified':None})
(r/'generated-review.json').write_text(json.dumps(results,indent=2))
for x in results:print(x['id'],x['stage'],x['geometry_triage_pass'],round(x['target_trimer_CA_RMSD_A'],3),round(x['old_epitope_position_jaccard'],3),x['binder_sequence'])

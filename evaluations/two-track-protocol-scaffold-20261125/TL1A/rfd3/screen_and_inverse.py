import copy,csv,gzip,hashlib,itertools,json,os,random,re,subprocess,sys
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import MMCIFParser,PDBIO,PDBParser
from Bio.SeqUtils import seq1,seq3
from Bio.PDB.SASA import ShrakeRupley

w=Path(__file__).resolve().parent
e=w.parents[2]
project=e.parent
tool=project.parents[2]/'opt/cjcup-toolkit-v14'
assert (tool/'ProteinMPNN/protein_mpnn_run.py').is_file(),tool
data=json.loads((w.parent/'matched-input-audit.json').read_text())
pdb=PDBParser(QUIET=True)
cif=MMCIFParser(QUIET=True)
full=pdb.get_structure('full',data['source_paths'][0])
source=full[0]
fragment=data['source_motif_positions']
fragment_residues=[source['D'][k] for k in fragment]
expected={c:[source[c][j] for j in range(1,181)] for c in 'ABC'}
known={r['sequence'] for r in csv.DictReader((project/'registry/candidates.tsv').open(),delimiter='\t') if r.get('sequence')}
heavy=lambda c:[a for r in c for a in r if a.element not in ('H','D')]
alph=lambda c:''.join(seq1(r.resname) for r in c)
backbone=('N','CA','C','O')
archive=e/'two-track-calibration-20261125'/'independent'
sys.path.insert(0,str(archive))
from screen import similarity as compare_family


def ca_coordinates(chain):
    return np.asarray([r['CA'].coord for r in chain],dtype=np.float64)


def historical_families():
    refs={'tl_prospective_fixed_2':ca_coordinates(source['D'])}
    for row in json.loads((archive/'TL1A/nominees.json').read_text()):
        m=cif.get_structure(row['id'],row['source'])[0]
        refs[row['id']]=ca_coordinates(m[row['binder_chain']])
    return refs


def same_structural_family(result):
    return (result['aligned_fraction']>=0.80 and result['rmsd_A'] is not None
            and result['rmsd_A']<=2.0)


def fit(x,y):
    a,b=x.mean(0),y.mean(0)
    u,_,v=np.linalg.svd((x-a).T@(y-b))
    r=u@np.diag([1,1,np.linalg.det(u@v)])@v
    t=b-a@r
    return r,t,float(np.sqrt(np.mean(np.sum((x@r+t-y)**2,axis=1))))

def overlap_info(model):
    d=list(model['D'])
    x=heavy(d)
    all_contacts={}
    clashes=0
    for c in 'ABC':
        a=heavy(model[c])
        mat=cdist([z.coord for z in x],[z.coord for z in a])
        pairs={(int(x[i].parent.id[1]),int(a[j].parent.id[1])) for i,j in zip(*np.where(mat<4.5))}
        all_contacts[c]={'binder_target_pairs':len(pairs),'target_residues':sorted({j for i,j in pairs})}
        clashes+=int((mat<1.5).sum())
    return {'contacts_4p5A':all_contacts,'hard_clashes_lt_1p5A':clashes,
            'maximum_C_N_A':max(float(np.linalg.norm(b['N'].coord-a['C'].coord)) for a,b in zip(d,d[1:]))}

def common_atoms(first, second):
    pair=[first.copy(),second.copy()]
    model0,model1=pair
    kept={}
    for ch in 'ABCD':
        c0,c1=model0[ch],model1[ch]
        ids=set(c0.child_dict)&set(c1.child_dict)
        atoms=0
        for c in (c0,c1):
            for r in list(c):
                if r.id not in ids:c.detach_child(r.id)
        for key in sorted(ids):
            r0,r1=c0[key],c1[key]
            a=set(z.id for z in heavy([r0]))&set(z.id for z in heavy([r1]))
            assert set(backbone)<=a,(ch,key,a)
            for rr in (r0,r1):
                for zz in list(rr):
                    if zz.id not in a:rr.detach_child(zz.id)
            atoms+=len(a)
        kept[ch]=atoms
    return model0,model1,kept

def buried_area(model):
    measure=ShrakeRupley(n_points=50)
    complex_=model.copy()
    receptor=model.copy();receptor.detach_child('D')
    binder=model['D'].copy()
    measure.compute(receptor,level='A')
    measure.compute(binder,level='A')
    measure.compute(complex_,level='A')
    rec_all=sum(getattr(a,'sasa',0.) for a in receptor.get_atoms())
    rec_in=sum(getattr(a,'sasa',0.) for c in 'ABC' for a in complex_[c].get_atoms())
    binder_all=sum(getattr(a,'sasa',0.) for a in binder.get_atoms())
    binder_in=sum(getattr(a,'sasa',0.) for a in complex_['D'].get_atoms())
    return {'receptor_A2':float(rec_all-rec_in),'binder_A2':float(binder_all-binder_in)}

def motif_recovery(model,inds):
    pairs=data['paired_source_contacts']
    tr={i:j for i,j in zip(fragment,inds)}
    acquired=[]
    for c,i,j in pairs:
        a,b=heavy([model[c][i]]),heavy([model['D'][tr[j]]])
        if float(cdist([x.coord for x in a],[x.coord for x in b]).min())<4.5:
            acquired.append([c,i,j])
    return {'n':len(acquired),'N':len(pairs),'fraction':len(acquired)/len(pairs),
            'target_residues_by_chain':{c:sorted({i for l,i,j in acquired if l==c}) for c in 'ABC'},
            'pairs':acquired}

def write_pdb(m,path):
    io=PDBIO()
    io.set_structure(m)
    io.save(str(path))

def check_and_normalize(raw,tag,frag_positions,item):
    with gzip.open(raw,'rt') as handle:
        m=cif.get_structure(tag,handle)[0]
    binder=[c for c in m if len(c)==80]
    targets=[c for c in m if len(c)==180]
    assert len(binder)==1 and len(targets)==3,[(c.id,len(c)) for c in m]
    b=list(binder[0])
    sequence=''.join(seq1(b[j-1].resname) for j in frag_positions)
    assert sequence==data['source_motif_sequence'],sequence
    raw_motif=[];ref_motif=[];fixed_common=[]
    for p,q in zip(frag_positions,fragment_residues):
        r=b[p-1]
        for k in backbone:
            assert k in q and k in r,(p,k)
        for a in q:
            if a.element not in ('H','D') and a.name in r:
                raw_motif.append(r[a.name].coord)
                ref_motif.append(a.coord)
                fixed_common.append([p,a.name])
    expected_atoms=len(heavy(fragment_residues))
    assert len(raw_motif)==expected_atoms,('missing fixed heavy atoms',len(raw_motif),expected_atoms)
    fits=[]
    for perm in itertools.permutations(targets):
        if any(alph(s)!=alph(expected[c]) for c,s in zip('ABC',perm)):
            continue
        x=np.array([r['CA'].coord for s in perm for r in s])
        y=np.array([r['CA'].coord for c in 'ABC' for r in expected[c]])
        rot,trans,d=fit(x,y)
        shift=float(np.sqrt(np.mean(np.sum((np.array(raw_motif)@rot+trans-ref_motif)**2,axis=1))))
        fits.append((d,shift,perm,rot,trans))
    assert fits,'no full target sequence match for fixed trimer'
    physically=[x for x in fits if x[0]<=0.5]
    assert physically,[r[0] for r in fits]
    d,f,labels,rot,trans=min(physically,key=lambda x:(x[1],x[0]))
    item.update(target_fit_CA_RMSD_A=d,motif_fit_common_heavy_RMSD_A=f,motif_heavy_atom_count=expected_atoms,
                raw_binder_chain=binder[0].id,raw_target_output_to_canonical={s.id:c for c,s in zip('ABC',labels)})
    assert f<=0.60,'motif geometry did not remain rigidly attached to target'
    raw_core=source.copy()
    for c in list(raw_core):raw_core.detach_child(c.id)
    for canonical,original in zip('ABC',labels):
        chain=original.copy()
        chain.id=canonical
        residues=list(chain)
        for r in residues:chain.detach_child(r.id)
        for n,r in enumerate(residues,1):
            r.id=(' ',n,' ')
            for a in list(r):
                if a.element in ('H','D'):
                    r.detach_child(a.id)
                else:
                    a.coord=np.array(a.coord@rot+trans,dtype=np.float32)
            chain.add(r)
        raw_core.add(chain)
    aligned_binder=binder[0].copy()
    aligned_binder.id='D'
    rr=list(aligned_binder)
    for r in rr:
        aligned_binder.detach_child(r.id)
    for k,r in enumerate(rr,1):
        r.id=(' ',k,' ')
        assert all(h in r for h in backbone),('incomplete binder backbone',k)
        for a in list(r):
            if a.element in ('H','D'):
                r.detach_child(a.id)
            else:
                a.coord=np.array(a.coord@rot+trans,dtype=np.float32)
        aligned_binder.add(r)
    raw_core.add(aligned_binder)
    item['raw_generation_aligned_to_input_core']=overlap_info(raw_core)
    item['raw_generation_motif_contacts']=motif_recovery(raw_core,frag_positions)
    raw_summary=item['raw_generation_aligned_to_input_core']
    assert raw_summary['maximum_C_N_A']<=1.8,'broken generation chain'
    normal=source.copy()
    normal.detach_child('D')
    elected=aligned_binder.copy()
    for j,r in enumerate(elected,1):
        if j not in frag_positions:
            for a in list(r):
                if a.name not in backbone:
                    r.detach_child(a.id)
            r.resname='ALA'
    normal.add(elected)
    a,b,atoms=common_atoms(raw_core,normal)
    ca,cb=overlap_info(a),overlap_info(b)
    item['matched_atom_geometry']={'common_atom_counts':atoms,'raw':ca,'normalized':cb,
                                     'buried_area_raw_A2':buried_area(a),
                                     'buried_area_normalized_A2':buried_area(b),
                                     'comparison_atom_scope':'intersection of heavy atom IDs on same indexed residues; target stays complete'}
    assert not ca['hard_clashes_lt_1p5A'],'hard cross-chain overlap on common atom geometry'
    assert item['raw_generation_motif_contacts']['fraction']>=0.70,'raw motif contact support below 70%'
    item['normalized_before_inverse']=overlap_info(normal)
    item['normalized_motif_contacts']=motif_recovery(normal,frag_positions)
    rec=item['normalized_motif_contacts']
    assert rec['fraction']>=0.70,'poor conservation of recurrent contacts after normalization'
    got={tuple(p) for p in rec['pairs']}
    per_segment=[dict(expected=len(p),observed=sum(tuple(x) in got for x in p))
                 for p in data['paired_contacts_by_source_segment']]
    item['normalized_motif_contacts_by_source_segment']=per_segment
    assert all(p['observed']/p['expected']>=0.70 for p in per_segment),'one motif seat lost designed contacts' 
    assert all(len(rec['target_residues_by_chain'][c])>=3 for c in ('A','C')),'intended two-protomer contact absent'
    assert not item['normalized_before_inverse']['hard_clashes_lt_1p5A'],'full-target hard overlap'
    return normal

def inverse(m,tag,frag_positions,item):
    folder=w/'inverse'/tag
    folder.mkdir(parents=True,exist_ok=True)
    path=folder/(tag+'.pdb')
    write_pdb(m,path)
    fixed=folder/'fixed.jsonl'
    fixed.write_text(json.dumps({tag:{**{c:[] for c in 'ABC'},'D':frag_positions}})+'\n')
    cmd=[str(tool/'modern-reuse-env/bin/python'),'-u',str(tool/'ProteinMPNN/protein_mpnn_run.py'),
        '--pdb_path',str(path),'--pdb_path_chains','D','--fixed_positions_jsonl',str(fixed),'--out_folder',str(folder),
        '--num_seq_per_target','12','--sampling_temp','0.18','--batch_size','4','--use_soluble_model',
        '--model_name','v_48_020','--omit_AAs','C','--seed','644']
    with (folder/'mpnn.log').open('w') as log:
        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='4'))
    f=folder/'seqs'/(tag+'.fa')
    lines=f.read_text().splitlines()
    seqs=[]
    for header,seq in zip(lines[2::2],lines[3::2]):
        s=seq.split('/')[-1]
        found=re.search(r'(?<!global_)score=([0-9.]+)',header)
        if len(s)!=80 or not found or any(x not in 'ACDEFGHIKLMNPQRSTVWY' for x in s):continue
        assert ''.join(s[j-1] for j in frag_positions)==data['source_motif_sequence'],'fixed peptide sequence altered during inverse folding'
        if s in known or 'C' in s or re.search(r'N[^P][ST]',s):continue
        seqs.append((float(found.group(1)),s))
    item['inverse_unique_qualifying_sequences']=len(set(s for _,s in seqs))
    if not seqs:return None
    score,seq=min(seqs)
    known.add(seq)
    model=m.copy()
    for r,aa in zip(model['D'],seq):
        r.resname=seq3(aa).upper()
    after=folder/'normalized-proposal.pdb'
    write_pdb(model,after)
    item['inverse_common_atom_contacts']=overlap_info(model)
    assert item['inverse_common_atom_contacts']==item['normalized_before_inverse']
    item['inverse_contact_caveat']='Backbone plus fixed motif heavy atoms only; variable side-chain geometry requires an untemplated refold.'
    cid=f'tl_dualmotif69_{tag.split("_")[-1]}_1'
    return {'id':cid,'sequence':seq,'sequence_sha256':hashlib.sha256(seq.encode()).hexdigest(),
            'source':str(after),'source_model':str(after),'parent':'tl_prospective_fixed_2','parent_id':'tl_prospective_fixed_2',
            'binder_chain':'D','target_output_to_canonical':{c:c for c in 'ABC'},'target_map':{c:c for c in 'ABC'},
            'own_design':True,'pose_basis':'design','motif_positions':frag_positions,'mpnn_score':score,
            'requires_monomer_gate':True,'stage':'prioritized_after_geometry_and_inverse','role':'rfd3_dual_motif_design','backbone':tag,'geometry_pass':True,'rejection_reasons':[],
            'source_record':str(w.parent/'matched-input-audit.json'),'raw_model':str(item['source'])}

def save(name,data):
    f=w/name
    tmp=w/(name+'.tmp')
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    tmp.replace(f)

def main():
    audit=[];selected=[]
    families=historical_families()
    for proto,inds in data['binder_motif_positions_in_products'].items():
        matches=list((w/'raw').glob(f'*_{proto}_*_model_0.cif.gz'))
        # RFD3 has emitted an unprefixed inference UUID in some builds. Retain the
        # explicit input name in all matching forms and check unique output.
        if not matches:matches=[x for x in (w/'raw').glob('*_model_0.cif.gz') if proto in x.name]
        assert len(matches)==1,(proto,matches)
        item={'prototype':proto,'source':str(matches[0]),'accepted':False}
        audit.append(item)
        try:
            model=check_and_normalize(matches[0],proto,inds,item)
        except (ValueError,AssertionError) as err:
            item['stop']='geometry'
            item['reason']=str(err)
        else:
            current=ca_coordinates(model['D'])
            compared={k:compare_family(current,ref) for k,ref in families.items()}
            item['CE_structural_lineage']=compared
            same=[k for k,result in compared.items() if same_structural_family(result)]
            if same:
                item['stop']='lineage'
                item['reason']='CA family already represented by '+', '.join(same)
            else:
                proposal=inverse(model,proto,inds,item)
                if proposal is None:
                    item['stop']='inverse_folding'
                    item['reason']='no unique admissible sequence with preserved motif'
                else:
                    item['accepted']=True
                    item['stop']='ready_for_monomer'
                    selected.append(proposal)
                    families[proposal['id']]=current
        save('geometry-and-inverse.json',audit)
    # Keep one passing representative per lineage. The second full-complex
    # slot is a preregistered draw across spacer classes when eligible.
    ranked=sorted(selected,key=lambda q:(q['mpnn_score'],q['id']))
    seed=69007
    for q in ranked:
        gap=q['motif_positions'][5]-q['motif_positions'][4]-1
        q['exploratory_stratum']='spacer_le_25' if gap<=25 else 'spacer_gt_25'
    picks=ranked[:2]
    eligible=ranked[1:]
    pool=eligible
    if len(ranked)>2:
        different=[q for q in eligible if q['exploratory_stratum']!=ranked[0]['exploratory_stratum']]
        pool=different or eligible
        drawing=sorted(pool,key=lambda q:q['id'])
        chosen=random.Random(seed).choice(drawing)
        picks=[ranked[0],chosen]
        picks[0]['nomination_role']='best_scored_family'
        picks[1]['nomination_role']='stratified_exploration'
        reason='fixed-seed draw within different spacer stratum' if different else 'fixed-seed draw among distinct eligible families in available stratum'
    else:
        for q in picks:q['nomination_role']='available_ranked_family'
        reason='two or fewer qualifying families; no selection conflict, transfer reserved slot to ranks where available'
    if len(ranked)>2:
        exploratory_fallback=[q for q in sorted(pool,key=lambda q:q['id']) if q not in picks]
        conventional_fallback=[q for q in ranked if q not in picks and q not in exploratory_fallback]
        for q in exploratory_fallback:q['nomination_role']='stratified_exploration_fallback'
        for q in conventional_fallback:q['nomination_role']='ranked_fallback'
        monomer_panel=picks+exploratory_fallback+conventional_fallback
    else:
        monomer_panel=picks
    save('exploration-draw.json',{'seed':seed,
         'strata':'newly generated intervening spacer <=25 or >25 residues',
         'eligible_pool':[{k:q[k] for k in ('id','backbone','exploratory_stratum')} for q in eligible],
         'draw_pool':[{k:q[k] for k in ('id','exploratory_stratum')} for q in pool],
         'priority_ids':[q['id'] for q in picks], 'monomer_panel_order':[q['id'] for q in monomer_panel], 'reason':reason,
         'bypassed_geometry_gate':False,'reserved_slots':1,'branch_total_slot_cap':2})
    save('selected.json',picks)
    save('panel.json',monomer_panel)
    save('ledger-proposals.json',selected)
    # The main evaluator accepts the same shape for legacy and independent panels.
    save('proposals.json',picks)
    print(json.dumps({'prototype_count':len(audit),'selected_count':len(picks),
                      'stage':'ready' if selected else 'completed_without_eligible_geometry_or_sequence'}))

if __name__=='__main__':main()

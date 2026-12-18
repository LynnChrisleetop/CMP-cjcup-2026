from pathlib import Path
import argparse, csv, hashlib, json, os, re, subprocess, sys, time

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

work = Path(__file__).resolve().parent
project = work.parents[2]
archive = project/'evaluations/two-track-calibration-20261125'
sys.path.insert(0,str(archive/'independent'))
from screen import physical_summary, similarity

SPEC = work/'design.yaml'
previous = json.loads((archive/'independent/IL7RA/generation-command.json').read_text())
cache = previous[previous.index('--cache')+1]
SITE = Path(previous[1]).parents[1]/'lib/python3.12/site-packages'
REQUESTED = 3

def write(name, data):
    path = work/name
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,indent=2)+'\n')
    tmp.replace(path)

def status(stage, **extra):
    write('generation-state.json',dict(stage=stage, requested_scaffolds=REQUESTED,
                                       observed_at_unix=time.time(), **extra))

def run(args,name, gpu):
    env = dict(os.environ,PYTHONPATH=str(SITE),OMP_NUM_THREADS='4',HF_HUB_OFFLINE='1',
               PYTHONDONTWRITEBYTECODE='1')
    if not gpu:
        env['CUDA_VISIBLE_DEVICES']=''
    with (work/name).open('a') as log:
        subprocess.run(args,cwd=work,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)

def check():
    run(previous[:2]+['check',str(SPEC),'--output',str(work/'checked'),'--cache',cache],
        'input-check.log', False)
    assert (work/'checked/design.cif').stat().st_size>0

def aa(chain):
    return ''.join(seq1(x.resname) for x in chain)

def atoms(entity):
    return np.array([a.coord for a in entity.get_atoms() if a.element not in {'H','D'}])

def ca(chain):
    return np.array([r['CA'].coord for r in chain])

def screen():
    audit=json.loads((work/'alt-audit.json').read_text())
    opts=audit['gate']
    target_seq=''.join((archive/'bridge/IL7RA/inputs/target.fasta').read_text().splitlines()[1:])
    footprint=[set(v) for v in audit['archived_footprints_uniprot'].values()]
    files=sorted((work/'outputs/intermediate_designs_inverse_folded').glob('*.cif'))
    assert files, 'no inverse-folded structures'
    candidates=list(csv.DictReader((project/'registry/candidates.tsv').open(),delimiter='\t'))
    known={x['sequence_sha256'] for x in candidates}
    model_dir=archive/'IL7RA-surface/inference/seed62'
    reference_ids=('il7_long_design_7_1','il7_boltz_independent_design_3_0','il7_independent_surface_f847376e8d')
    pdb=PDBParser(QUIET=True)
    reference_shapes={cid:ca(pdb.get_structure(cid,model_dir/cid/'model.pdb')[0]['D'])
                      for cid in reference_ids}
    parser=MMCIFParser(QUIET=True)
    selected=[]
    visited=set()
    for f in files:
        model=parser.get_structure(f.stem,f)[0]
        targets=[c for c in model if aa(c)==target_seq]
        assert len(targets)==1, (str(f),[(c.id,len(c)) for c in model])
        target=targets[0]
        binder,=[c for c in model if c is not target]
        assert len(target)==219 and len(binder) in range(76,89)
        seq=aa(binder)
        key=hashlib.sha256(seq.encode()).hexdigest()
        target_rows=list(target)
        assert [r.id[1] for r in target_rows]==list(range(1,220))
        heavy=atoms(binder)
        by_res={j+21:float(cdist(atoms(r),heavy).min()) for j,r in enumerate(target_rows)}
        hits={i for i,d in by_res.items() if d<=4.5}
        anchors = sorted(hits & set(audit['anchors_uniprot']))
        similarity_old=max(len(hits&t)/max(1,len(hits|t)) for t in footprint)
        glyco=np.array([target[i-20]['ND2'].coord for i in audit['protected_glyco_positions_uniprot']])
        glyco_distance=float(cdist(glyco,heavy).min())
        tail_distance=float(cdist([target[219]['C'].coord],heavy).min())
        geometry,_=physical_summary([target],binder)
        nearest=float(cdist(atoms(target),heavy).min())
        cn=max(float(np.linalg.norm(x['C'].coord-y['N'].coord)) for x,y in zip(binder,list(binder)[1:]))
        near_by_family={cid:similarity(ca(binder),xyz_ref) for cid,xyz_ref in reference_shapes.items()}
        same_family=any(q['rmsd_A'] is not None and q['rmsd_A']<=2 and
                       q['aligned_fraction']>=.8 for q in near_by_family.values())
        cid='il7_d2_alt64_'+f.stem
        reason=[]
        if key in known or key in visited:reason.append('sequence_duplicate')
        if set(seq)-set('ADEFGHIKLMNPQRSTVWY'):reason.append('sequence_alphabet_or_cysteine')
        if re.search('N[^P][ST]',seq):reason.append('binder_sequon')
        if cn>1.8:reason.append('binder_backbone_gap')
        if nearest<opts['minimum_heavy_overlap_A']:reason.append('heavy_cross_chain_clash')
        if len(hits)<opts['min_target_residues'] or geometry['binder_backbone_burial_A2']<60:
            reason.append('insufficient_interface')
        if len(anchors)<opts['min_anchor_residues']:reason.append('alternate_anchor_contacts')
        if similarity_old>opts['max_old_footprint_Jaccard']:reason.append('overlap_existing_face')
        if glyco_distance<opts['min_glycan_attachment_A']:reason.append('glycan_attachment_proximity')
        if tail_distance<opts['min_tail_attachment_A']:reason.append('tail_attachment_proximity')
        if same_family:reason.append('known_structure_family')
        visited.add(key)
        selected.append(dict(id=cid,sequence=seq,source=str(f),binder_chain=binder.id,
                             target_chain=target.id,target_output_to_canonical={target.id:'A'},
                             alignment_core_uniprot=audit['alignment_core_uniprot'],
                             sequence_sha256=key,backbone=f.stem.rsplit('_',1)[0],
                             contacted_target_uniprot=sorted(hits),anchor_hits_uniprot=anchors,
                             old_footprint_max_jaccard=similarity_old,min_ND2_attachment_clearance_A=glyco_distance,
                             min_C_terminal_anchor_clearance_A=tail_distance,minimum_heavy_A=nearest,
                             max_backbone_cn_A=cn,geometry=geometry,nearest_families=near_by_family,
                             rejection_reasons=reason,geometry_pass=not reason))
    write('geometry.json',selected)
    # A single inverse-fold sequence per backbone reaches the shared pass list.
    pool=sorted((x for x in selected if x['geometry_pass']),
                key=lambda x:(-len(x['anchor_hits_uniprot']),-x['geometry']['binder_backbone_burial_A2'],x['id']))
    by_backbone={}
    for x in pool:
        by_backbone.setdefault(x['backbone'],x)
    handoff=[]
    handoff_shapes=[]
    for row in by_backbone.values():
        structure=parser.get_structure('x',row['source'])[0][row['binder_chain']]
        coords=ca(structure)
        comparisons=[similarity(coords,prior) for prior in handoff_shapes]
        if any(q['rmsd_A'] is not None and q['rmsd_A']<=2 and q['aligned_fraction']>=.8
               for q in comparisons):
            continue
        handoff_shapes.append(coords)
        handoff.append(row)
    chosen=handoff[:2]
    write('selected.json',chosen)
    status('complete', generated_scaffolds=len({x['backbone'] for x in selected}),
           inverse_folded=len(selected), geometry_pass=sum(x['geometry_pass'] for x in selected),
           distinct_nominations=len(chosen))
    return selected

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--check-only',action='store_true')
    cli.add_argument('--screen-only',action='store_true')
    args=cli.parse_args()
    if args.check_only:
        check()
        status('ready')
        return
    try:
        if not args.screen_only and not (work/'GENERATION_COMPLETE').exists():
            if not (work/'checked/design.cif').is_file():
                check()
            command=previous.copy()
            command[3]=str(SPEC)
            command[command.index('--num_designs')+1]=str(REQUESTED)
            command[command.index('--output')+1]=str(work/'outputs')
            write('generation-command.json',command)
            status('generating')
            run(command,'generation.log',True)
            files=list((work/'outputs/intermediate_designs').glob('*.cif'))
            assert len(files)==REQUESTED, len(files)
            (work/'GENERATION_COMPLETE').touch()
        status('geometry')
        screen()
    except (Exception, KeyboardInterrupt) as e:
        status('failed', error=str(e))
        raise

if __name__=='__main__':
    main()

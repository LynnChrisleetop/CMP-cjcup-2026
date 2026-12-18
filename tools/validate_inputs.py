#!/usr/bin/env python3
"""Offline archive integrity, sequence/mapping and TL1A pilot validation."""
import argparse,csv,hashlib,json,sys
from pathlib import Path
from collections import defaultdict
from Bio import SeqIO
from Bio.PDB import PDBParser,MMCIFParser
from Bio.PDB.Polypeptide import protein_letters_3to1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def validate(root):
    errors=[]; targets=[]; checked=0
    def check(ok,msg):
        if not ok: errors.append(msg)
    for cfg in sorted((root/'configs/target_inputs').glob('*_human.json')):
        c=json.loads(cfg.read_text()); tid=c['target_id']
        base=root/'targets'/tid/'prepared/2026-11-03/human'
        m=json.loads((base/'manifest.json').read_text())
        check(sha(cfg)==m['config_sha256'],tid+': config hash mismatch')
        for section,key,origin in [('inputs','path_relative_to_config',cfg.parent),('outputs','path_relative_to_output',base)]:
            for item in m[section]:
                f=(origin/item[key]).resolve()
                check(f.is_file(),str(f)+': missing')
                if f.is_file(): check(sha(f)==item['sha256'],str(f)+': hash mismatch')
                checked+=1
        seq=str(SeqIO.read(cfg.parent/c['target_fasta'],'fasta').seq)
        check(len(seq)==c['target_end']-c['target_start']+1,tid+': range length')
        check(set(seq)<=set('ACDEFGHIKLMNPQRSTVWY'),tid+': invalid target residues')
        u=json.loads((cfg.parent/c['uniprot_json']).read_text())
        check(seq==u['sequence']['value'][c['target_start']-1:c['target_end']],tid+': UniProt slice mismatch')
        structures=[]
        for sf in sorted(base.glob('*.summary.json')):
            s=json.loads(sf.read_text())
            rows=list(csv.DictReader((base/s['mapping_file']).read_text().splitlines(),delimiter='\t'))
            grouped=defaultdict(list)
            for row in rows: grouped[row['label_chain']].append(row)
            for chain,rr in grouped.items():
                check(sorted(int(r['target_index']) for r in rr)==list(range(1,len(seq)+1)),tid+': incomplete/duplicate mapping '+chain)
                for r in rr:
                    ix=int(r['target_index'])
                    check(1<=ix<=len(seq) and r['target_aa']==seq[ix-1],tid+': mapping sequence '+chain+':'+str(ix))
                    check(int(r['uniprot_index'])==c['target_start']+ix-1,tid+': UniProt index')
            structures.append({'id':s['structure_id'],'mapping_rows':len(rows),'chains':[{'label_chain':a['label_chain'],'auth_chains':a['auth_chains'],'observed_CA_residues':a['observed_CA_residues'],'missing':a.get('mapped_without_coordinates',[]),'sequence_mismatch_residues':a.get('sequence_mismatch_residues',[])} for a in s['accepted_target_chains']],'warnings':s.get('warnings',[])})
        targets.append({'target':tid,'length':len(seq),'structures':structures})
    base=root/'targets/TL1A/prepared/2026-11-03/human'
    pdb=base/'design_input/2RE9_assembly_ABC.pdb'
    model=PDBParser(QUIET=True).get_structure('pilot',pdb)[0]
    source=MMCIFParser(QUIET=True).get_structure('source',base/'2RE9_assembly.target_observed.cif')[0]
    cfg=json.loads((root/'configs/generation/TL1A_pilot.settings.json').read_text())
    advanced=json.loads((root/'configs/generation/TL1A_pilot.advanced.json').read_text())
    check(set(cfg['chains'].split(','))==set(c.id for c in model), 'pilot chain mismatch')
    seq=str(SeqIO.read(root/'targets/TL1A/official_human.fasta','fasta').seq)
    for chain in model:
        check([r.id[1] for r in chain]==list(range(17,181)),'pilot residue numbering '+chain.id)
        for r in chain:
            check(protein_letters_3to1.get(r.resname)==seq[r.id[1]-1], 'pilot sequence '+chain.id+str(r.id))
            check(all(a in r for a in ['N','CA','C','O']),'pilot incomplete backbone '+chain.id+str(r.id))
            for a in r:
                try: check(float(abs(a.coord-source[chain.id][r.id][a.id].coord).max())<=0.0011,'pilot changed coordinates')
                except KeyError: check(False,'pilot atom absent from CIF')
    for hot in cfg['target_hotspot_residues'].split(','):
        check(hot[0] in model and (' ',int(hot[1:]),' ') in model[hot[0]],'missing hotspot '+hot)
    check(40<=cfg['lengths'][0]<=cfg['lengths'][1]<=100,'pilot length outside archived minibinder rule')
    check(advanced.get('max_trajectories')==2,'pilot trajectory limit changed')
    check(cfg['number_of_final_designs']==1,'pilot acceptance limit changed')
    upstream=root/'vendor/BindCraft/settings_advanced/default_4stage_multimer.json'
    if upstream.exists():
        defaults=json.loads(upstream.read_text())
        check(not(set(defaults)-set(advanced)),'advanced missing upstream keys '+str(sorted(set(defaults)-set(advanced))))
    return {'status':'pass' if not errors else 'fail','files_hashed':checked,'targets':targets,'pilot':{'chains':['A','B','C'],'residues_per_chain':164,'hotspots':cfg['target_hotspot_residues'],'max_trajectories':2,'pdb_sha256':sha(pdb)},'errors':errors,'scope':'Offline archived inputs; not GPU readiness, binding validation or current official-rule confirmation.'}
if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]); a.add_argument('--out',type=Path,required=True); args=a.parse_args()
    result=validate(args.root); args.out.parent.mkdir(parents=True,exist_ok=True); args.out.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({'status':result['status'],'files_hashed':result['files_hashed'],'targets':len(result['targets']),'errors':result['errors']},ensure_ascii=False)); sys.exit(bool(result['errors']))

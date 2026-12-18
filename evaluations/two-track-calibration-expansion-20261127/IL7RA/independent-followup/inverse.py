import hashlib,json,os,re,subprocess,time
from pathlib import Path
from Bio.PDB import PDBParser,PDBIO
from Bio.SeqUtils import seq1,seq3

r=Path(__file__).resolve().parent
runtime=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/modern-reuse-env/bin/python')
code=r/'vendor/LigandMPNN/run.py'
weights={'ligand_mpnn':r/'vendor/weights/ligandmpnn_v_32_020_25.pt',
         'soluble_mpnn':r/'vendor/weights/solublempnn_v_48_020.pt'}
cfg=json.loads((r/'generation-inputs.json').read_text())
fixed=cfg['input_by_backbone']
policy=cfg['mpnn']
def h(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
P=PDBParser(QUIET=True)
all_rows=[];logs=[]
seen=set()
for key,input in fixed.items():
    path=Path(input['conditioned_input'])
    assert h(path)==input['conditioned_input_sha256']
    model=P.get_structure(key,path)[0]
    for arm,weight in weights.items():
        dest=r/'inverse'/key/arm
        dest.mkdir(exist_ok=True,parents=True)
        cmd=[str(runtime),'-Bu',str(code),'--model_type',arm,f'--checkpoint_{arm}',str(weight),
             '--pdb_path',str(path),'--out_folder',str(dest),'--chains_to_design','D',
             '--fixed_residues',' '.join(f'D{p}' for p in input['fixed_residues']),
             '--seed',str(policy['seed']),'--number_of_batches','1','--batch_size',str(policy['samples_per_arm_per_backbone']),
             '--temperature',str(policy['temperature']),'--omit_AA',policy['omit_amino_acid'],
             '--ligand_mpnn_use_side_chain_context','1','--ligand_mpnn_use_atom_context','1','--pack_side_chains','0','--omit_AA_per_residue',str(r/'site-84-omit.json')]
        env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',
                 PYTHONPATH=str(r/'vendor/deps'))
        start=time.monotonic()
        save(dest/'command.json',cmd)
        log=dest/'inverse.log'
        with log.open('w') as fh:
            cp=subprocess.run(cmd,cwd=code.parent,stdout=fh,stderr=subprocess.STDOUT,env=env,check=False)
        rec=dict(backbone=key,arm=arm,wall_s=time.monotonic()-start,exit=cp.returncode,weights_sha256=h(weight),
                 condition_input_sha256=h(path),source_runtime_code_sha256=h(code),expected_draws=policy['samples_per_arm_per_backbone'])
        if cp.returncode:
            save(r/'inverse-execution.json',[*logs,rec])
            raise RuntimeError(f'{key}/{arm} failed: {log}')
        records=(dest/'seqs'/f'{key}.fa').read_text().splitlines()
        raw=records[2:]
        assert len(raw)==2*policy['samples_per_arm_per_backbone'],(key,arm,len(raw))
        options=[]
        for index,(head,sequence) in enumerate(zip(raw[::2],raw[1::2]),1):
            tokens=re.split(r'[:,/]',sequence)
            candidates=[x for x in tokens if len(x)==input['length']]
            assert len(candidates)==1,(key,arm,len(sequence),[len(x) for x in tokens])
            seq=candidates[0]
            assert set(seq)<=set('ACDEFGHIKLMNPQRSTVWY')
            assert all(seq[i-1]==input['source_chain_D'][i-1] for i in input['fixed_residues']),(key,arm,index)
            changes=[i for i,(a,b) in enumerate(zip(seq,input['source_chain_D']),1) if a!=b]
            dup=(seq in seen or not changes)
            seen.add(seq)
            entry=dict(id=f'il7ra_cal_{key}_{arm}_{index}',backbone=key,arm=arm,sequence=seq,
                       sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),source_original=str(path),
                       parent=input['parent'],cohort=arm,duplicate_or_parent=dup,changed_positions=changes,
                       model_metadata=head,conditioning_config=str(dest/'command.json'))
            if not dup:
                new=model.copy()
                for res,a in zip(new['D'],seq):
                    if res.resname!=seq3(a).upper():
                        res.resname=seq3(a).upper()
                        for atom in list(res):
                            if atom.name not in {'N','CA','C','O'}:res.detach_child(atom.name)
                pdb=dest/f"{entry['id']}.pdb"
                io=PDBIO();io.set_structure(new);io.save(str(pdb))
                assert ''.join(seq1(q.resname) for q in P.get_structure('d',pdb)[0]['D'])==seq
                entry.update(source=str(pdb),source_sha256=h(pdb),binder_chain='D',
                  own_design=True,groups=cfg['groups_uniprot'],alignment_core_uniprot=cfg['alignment_core_uniprot'])
            options.append(entry)
            all_rows.append(entry)
        rec.update(raw_draws=len(options),unique_not_parent=sum(not o['duplicate_or_parent'] for o in options))
        logs.append(rec)
        save(r/'inverse-execution.json',logs)
save(r/'inverse-proposals.json',all_rows)
print('draws',len(all_rows),'unique not parent',sum(not x['duplicate_or_parent'] for x in all_rows))

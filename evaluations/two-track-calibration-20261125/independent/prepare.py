from pathlib import Path
import json,os,subprocess
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

work=Path(__file__).resolve().parent
evaluations=work.parents[1]
project=evaluations.parent
pilot=evaluations/'il7ra-independent-pilot-20261125'
old=evaluations/'tl1a-rfd4-confirmed-face-20261125'
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
runtime='/root/.local/share/uv/python/cpython-3.12.11-linux-x86_64-gnu/bin/python3.12'
boltz=base/'opt/boltzgen-v6-env'
cache=base/'cache/boltzgen-v6/models'
prior=json.loads((pilot/'generation-command.json').read_text())
target_core=(project/'runs/TL1A/tool-expansion-v14-20261118/inputs/target_core_ABC.pdb').resolve()
reference=PDBParser(QUIET=True).get_structure('x',target_core)[0]
archive=work.parent/'bridge'
file_seq=''.join(seq1(x.resname) for x in reference['A'])
full=''.join((archive/'TL1A/inputs/target.fasta').read_text().splitlines()[1:])
for chain in 'ABC':
    assert [x.id[1] for x in reference[chain]]==list(range(17,181))
    assert ''.join(seq1(x.resname) for x in reference[chain])==full[16:]
hotspot_model=json.loads((old/'anchor-audit.json').read_text())['hotspots_model_index']
hotspots=[x-16 for x in hotspot_model]
configs={
 'TL1A':dict(entities=[{'protein':{'id':'D','sequence':'80'}},
    {'file':{'path':str(target_core),'include':[{'chain':{'id':c}} for c in 'ABC'],
             'binding_types':[{'chain':{'id':'A','binding':','.join(map(str,hotspots))}}],
             'structure_groups':'all'}}]),
 'IL7RA':json.loads((pilot/'design.yaml').read_text()),
}
conditions=dict(TL1A=dict(target_crop='full target indices 17–180 of each of A/B/C in generator; full target for ESMFold2',
                          full_target_anchor_indices=hotspot_model,structure_relative_anchor_indices=hotspots,
                          anchor_residues=[file_seq[j-1] for j in hotspots],previous_comparator=str(old)),
                IL7RA=dict(target_face='same archived 7_1 consensus face as first BoltzGen pilot',previous_comparator=str(pilot)))
for target,config in configs.items():
    folder=work/target
    folder.mkdir(exist_ok=True)
    d=folder/'design.yaml'
    d.write_text(json.dumps(config,indent=2)+'\n')
    cmd=prior.copy()
    cmd[3]=str(d)
    cmd[cmd.index('--output')+1]=str(folder/'outputs')
    cmd[cmd.index('--num_designs')+1]='4'
    (folder/'generation-command.json').write_text(json.dumps(cmd,indent=2)+'\n')
    (folder/'conditioning.json').write_text(json.dumps(conditions[target],indent=2)+'\n')
    env=dict(os.environ,PYTHONPATH=str(boltz/'lib/python3.12/site-packages'),HF_HUB_OFFLINE='1',CUDA_VISIBLE_DEVICES='')
    check=[runtime,str(boltz/'bin/boltzgen'),'check',str(d),'--output',str(folder/'checked'),'--cache',str(cache)]
    with (folder/'input-check.log').open('w') as log:
        subprocess.run(check,cwd=folder,env=env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=90)

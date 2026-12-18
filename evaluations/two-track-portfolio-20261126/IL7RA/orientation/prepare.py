from pathlib import Path
import json,os,subprocess,hashlib
here=Path(__file__).resolve().parent
ev=here.parents[2]
old=here.parent
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
pre=json.loads((old/'generation-inputs.json').read_text())
cmd=json.loads((old/'verified-face/generation-command.json').read_text())
source=ev/'two-track-calibration-20261125/IL7RA-surface/inference/seed62/il7_long_design_7_1/model.pdb'
reference=json.loads((old/'verified-face/design.yaml').read_text())['entities'][1]['file']
bindings=reference['binding_types']
arms=('free-orientation','fixed-two-fragments')
fixed_regions='9..11,17..19'
designed_around='1..8,12..16,20..83'
policy=dict(preregister={**pre['preregister'],'seeds':[92,93,94],'max_screen_nominees':2,'generation_reference_complex_sha256':hashlib.sha256(source.read_bytes()).hexdigest()})
for arm in arms:
    arm_path=here/arm
    arm_path.mkdir(exist_ok=True)
    group=[{'group':{'id':'A','visibility':1}}]
    design=[{'chain':{'id':'D'}}]
    if arm==arms[1]:
        group.append({'group':{'id':'D','res_index':fixed_regions,'visibility':1}})
        design=[{'chain':{'id':'D','res_index':designed_around}}]
    payload={'entities':[{'file':{'path':str(source),'include':[{'chain':{'id':'A'}},{'chain':{'id':'D','res_index':'1..83'}}],
               'structure_groups':group,'design':design,'binding_types':bindings}}]}
    q=arm_path/'design.yaml'
    q.write_text(json.dumps(payload,indent=2)+'\n')
    current=cmd.copy()
    current[3]=str(q)
    current[current.index('--output')+1]=str(arm_path/'outputs')
    current[current.index('--num_designs')+1]='2'
    (arm_path/'generation-command.json').write_text(json.dumps(current,indent=2)+'\n')
    policy[arm]={**pre['verified-face'],'seed_protocol':'same pinned runtime and same compute budget',
                  'checkpoint_designs':2,'conditioned_motifs':fixed_regions if arm==arms[1] else None}
    en=dict(os.environ,PYTHONPATH=str(base/'opt/boltzgen-v6-env/lib/python3.12/site-packages'),HF_HUB_OFFLINE='1',CUDA_VISIBLE_DEVICES='')
    with (arm_path/'input-check.log').open('w') as log:
        subprocess.run([current[0],current[1],'check',str(q),'--output',str(arm_path/'checked'),
                        '--cache',str(base/'cache/boltzgen-v6/models')],cwd=arm_path,env=en,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=90)
(here/'generation-inputs.json').write_text(json.dumps(policy,indent=2)+'\n')

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

r=Path(__file__).resolve().parent
ev=r.parents[1]
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
cal=ev/'two-track-calibration-20261125'
prev=cal/'independent/IL7RA'
full=ev/'two-track-dual-glycan-20261126/IL7RA/route-a/conformers/lead62.pdb'
P=PDBParser(QUIET=True)
p=P.get_structure('receptor',full)[0]['A']
seq=''.join(seq1(x.resname) for x in p)
assert seq==(cal/'bridge/IL7RA/inputs/target.fasta').read_text().splitlines()[1] and len(seq)==219
groups={'verified-face': [[75,77,79],[100,102,104]], 'alternative-D1':[[70,87],[89,91]]}
old=ev/'two-track-paired-codesign-20261126/IL7RA'
ref=json.loads((old/'route-1/plan.json').read_text())['design_support']
assert ref['exact_post_generation_gate'] and ref['patch']['contact_clusters']==groups['alternative-D1']
protected=[49,65,151,182,232,233]
blocked=set(i for pos in protected for i in range(pos-2,pos+3))|set(range(233,240))
old_cmd=json.loads((prev/'generation-command.json').read_text())
plans={}
for i,(key,zones) in enumerate(groups.items()):
    folder=r/key
    folder.mkdir(exist_ok=True)
    selected=set(j for z in zones for j in z)
    assert not selected&blocked
    anchors=','.join(str(j-20) for j in sorted(selected))
    reject=','.join(str(j-20) for j in sorted(blocked))
    y={'entities':[{'protein':{'id':'D','sequence':'76..88' if i==0 else '62..68'}},
       {'file':{'path':str(full),'include':[{'chain':{'id':'A'}}],
        'binding_types':[{'chain':{'id':'A','binding':anchors,'not_binding':reject}}],
        'structure_groups':'all'}}]}
    src=folder/'design.yaml'
    src.write_text(json.dumps(y,indent=2)+'\n')
    cmd=old_cmd.copy()
    cmd[3]=str(src)
    cmd[cmd.index('--output')+1]=str(folder/'outputs')
    cmd[cmd.index('--num_designs')+1]='4' if i==0 else '2'
    (folder/'generation-command.json').write_text(json.dumps(cmd,indent=2)+'\n')
    centroids=[np.array([p[j-20]['CA'].coord for j in z]).mean(0) for z in zones]
    plans[key]={'zones_uniprot':zones,'centroid_separation_A':float(np.linalg.norm(centroids[0]-centroids[1])),
                'checkpoint_designs':int(cmd[cmd.index('--num_designs')+1]),'sequence_per_design':2,
                'evidence_source':str(old/'route-1/plan.json') if i else str(cal/'IL7RA-surface/inference'),
                'alignment_core_uniprot':list(range(30,101)) if i else list(range(30,101))+list(range(130,206))}
    runtime=cmd[0]
    env=dict(os.environ,PYTHONPATH=str(base/'opt/boltzgen-v6-env/lib/python3.12/site-packages'),HF_HUB_OFFLINE='1',CUDA_VISIBLE_DEVICES='')
    with (folder/'input-check.log').open('w') as logfile:
        subprocess.run([runtime,cmd[1],'check',str(src),'--output',str(folder/'checked'),'--cache',
                        str(base/'cache/boltzgen-v6/models')],cwd=folder,env=env,stdout=logfile,stderr=subprocess.STDOUT,check=True,timeout=90)
plans['preregister']={'seeds':[89,90,91],'protocol':'paper_schedule','absolute_ipSAE_min':.55,
                      'comparison_with_7_1':'separate pair evidence','pose_RMSD_max_A':3,'pose_Jaccard_min':.6,
                      'max_screen_nominees':5,'target_sha256':hashlib.sha256(full.read_bytes()).hexdigest()}
(r/'generation-inputs.json').write_text(json.dumps(plans,indent=2)+'\n')

import csv,hashlib,importlib.util,json,shutil
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
root=here.parents[2]
known={x['sequence_sha256'] for x in csv.DictReader((root/'registry/candidates.tsv').open(),delimiter='\t')}
selected=json.loads((here/'selected-routes.json').read_text())
for name,pose in selected.items():
    source=here/name
    dest=here/f'fixed-{name}';dest.mkdir(exist_ok=True)
    for f in ('collect-px.py','finish.py','alternate-preregister.json','surface-audit.json'):
        shutil.copy2(source/f,dest/f)
    for f in ('public','conformers'):
        out=dest/f
        if not out.exists():out.symlink_to((source/f).resolve(),target_is_directory=True)
    spec=importlib.util.spec_from_file_location('f_'+name,dest/'collect-px.py')
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    model=m.cif.get_structure(pose['id'],pose['coords'])[0]
    assert m.aa(model['A'])==m.canonical and len(model['D'])==77
    assert pose['geometry']['binder_backbone_burial_A2']>=80 and pose['geometry']['binder_residues']>=4 and len(pose['frames'])>=3
    rows=m.inverse(dict(id=f'il7ra_fixed75_{pose["id"]}',backbone=f'scan_pose_{pose["id"]}',
                       own_design=True,role='fixed CPU pose fallback diagnostic',
                       parent='il7_long_design_7_1',generator='exact-geometry SolubleMPNN',
                       geometry_pass=True,robust_frames=pose['frames'],interface_geometry=pose['geometry'],
                       selected_pose_file=pose['coords'],fallback_condition='Corresponding PX route has zero backbone geometry passes'),model,known)
    eligible=[r for r in rows if r['geometry_pass'] and not r['property_flags']]
    shortlist=sorted(eligible,key=lambda r:(r['mpnn_score'],r['id']))[:1]
    known.update(x['sequence_sha256'] for x in rows)
    for fn,data in [('panel.json',shortlist),('cpu-proposals.json',rows)]:
        (dest/fn).write_text(json.dumps(data,indent=2)+'\n')
    man=['panel.json','cpu-proposals.json','alternate-preregister.json','collect-px.py','finish.py']
    (dest/'INPUT-SHA256SUMS').write_text(''.join(hashlib.sha256((dest/f).read_bytes()).hexdigest()+'  '+f+'\n' for f in man))
    print(name,'eligible',len(eligible),'nominated',len(shortlist))

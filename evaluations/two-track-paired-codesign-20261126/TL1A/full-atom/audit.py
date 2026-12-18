import hashlib
import json
import math
import subprocess
from pathlib import Path

here = Path(__file__).resolve().parent
branch = here.parent
batch = branch.parent
prior = batch.parent / 'two-track-clash-pose-20261126' / 'TL1A'
tool = batch / 'tools/molprobity'
reduce = tool / 'reduce/reduce_src/reduce'
probe = tool / 'probe/probe'
dictionary = tool / 'reduce/reduce_wwPDB_het_dict.txt'
geometry = json.loads((prior / 'geometry-audit.json').read_text())
inputs = {key: Path(value) / 'model.pdb' for key, value in geometry['coordinates'].items()}
cid = 'tl_dualmotif69_2_variant1_tail72'
for root in (prior, branch):
    for path in root.glob(f'**/seed[0-9]*/{cid}/model.pdb'):
        label = f'previous_{path.parts[-3]}' if root == prior else f'{path.parts[-5]}_{path.parts[-3]}'
        inputs[label] = path
for path in branch.glob('**/tl_prospective_fixed_2/model.pdb'):
    label = f'control_{path.parts[-5]}_{path.parts[-3]}'
    inputs[label] = path

def atoms(path, chain, residue):
    return {
        line[12:16].strip(): tuple(float(line[i:i+8]) for i in (30, 38, 46))
        for line in path.read_text().splitlines()
        if line.startswith('ATOM') and line[21] == chain and int(line[22:26]) == residue
    }

def angle(donor, hydrogen, acceptor):
    v = [x-y for x,y in zip(donor, hydrogen)]
    w = [x-y for x,y in zip(acceptor, hydrogen)]
    denom = math.hypot(*v)*math.hypot(*w)
    return math.degrees(math.acos(max(-1., min(1., sum(x*y for x,y in zip(v,w))/denom)))) if denom else None

def run(command, output, log):
    with output.open('w') as stdout, log.open('w') as stderr:
        result = subprocess.run(command, stdout=stdout, stderr=stderr)
    if result.returncode:
        raise RuntimeError(f'exit {result.returncode}: {log}')

def read_dots(output):
    rows = []
    for line in output.read_text().splitlines():
        bits = line.split(':')
        if len(bits)<8:
            continue
        source, target = bits[3].split(), bits[4].split()
        if len(source)>=4 and len(target)>=4 and source[1:3]==['30','ARG'] and target[1:3]==['117','TYR']:
            rows.append(dict(type=bits[2], source=source[-1], target=target[-1],
                             minimum_gap_A=float(bits[6]), representative_gap_A=float(bits[7])))
    return rows

def audit(label, path):
    out = here / label
    out.mkdir(exist_ok=True)
    hydrogenated = out / 'add-hydrogen.pdb'
    run([reduce, '-NOFLIP', '-DB', dictionary, path], hydrogenated, out / 'reduce.log')
    arg = atoms(hydrogenated, 'D', 30)
    if not {'CA','NH1','NH2'} <= arg.keys():
        return {'model':str(path),'status':'site_residue_missing_or_not_arg'}
    chains = {}
    for chain in 'ABC':
        tyr = atoms(hydrogenated, chain, 117)
        distances = {name: math.dist(arg[name],tyr['OH']) for name in ('NH1','NH2')}
        minimum = min(distances.values())
        orientations = {
            f'{nitrogen}:{hydrogen}': {
                'H_to_O_A': math.dist(arg[hydrogen],tyr['OH']),
                'N_H_O_degrees': angle(arg[nitrogen],arg[hydrogen],tyr['OH']),
            }
            for nitrogen in ('NH1','NH2')
            for hydrogen in arg if hydrogen.startswith('H') and math.dist(arg[nitrogen],arg[hydrogen]) < 1.2
        }
        dots = out / f'D-to-{chain}.probe'
        run([probe, '-u', '-condense', '-mc', '-nolim', '-once', 'chainD', f'chain{chain}', hydrogenated],
            dots, out/f'probe-{chain}.log')
        chains[chain] = dict(CA_distance_A=math.dist(arg['CA'],tyr['CA']),
                             N_to_O_A=distances, min_N_to_O_A=minimum,
                             raw_hard_overlap=minimum<1.5, N_O_vdw_penetration_A=3.07-minimum,
                             arg_donor_geometry=orientations, site_probe_dots=read_dots(dots))
    return {'model':str(path),'model_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'status':'complete','closest_backbone_protomer':min(chains,key=lambda c:chains[c]['CA_distance_A']),
            'chains':chains}

data = {
    'tools':{'Reduce':'6749e64de95fd37bc552014c03a0ababba8a8ef3','Probe':'f3e0fadd3986d228f3b37c17f4ec20a7391daf37'},
    'interpretation':'N/O radii sum 3.07 A is a pairwise screening proxy. Probe surface dot absence does not exclude directly measured overlaps. The prior 0.884 A positive control has no localized Probe dots.',
    'models':{label:audit(label,path) for label,path in sorted(inputs.items())},
}
pending = here / 'site-audit.pending'
pending.write_text(json.dumps(data,indent=2)+'\n')
pending.replace(here / 'site-audit.json')
print('audited',len(data['models']))

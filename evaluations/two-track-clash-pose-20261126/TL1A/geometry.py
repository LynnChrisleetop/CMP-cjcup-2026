from pathlib import Path
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.vectors import calc_dihedral
from scipy.spatial.distance import cdist
import json
import math
import sys
import numpy as np

work = Path(__file__).resolve().parent
prior = work.parents[1]
tail = 'tl_dualmotif69_2_variant1_tail72'
fixed = 'tl_prospective_fixed_2'
branches = prior / 'two-track-dual-glycan-20261126/TL1A/tail-contrast/inference'
old75 = prior / 'two-track-surface-direction-20261126/TL1A/property-pair/inference'
parser = PDBParser(QUIET=True)
target_length = 180
backbone = {'N', 'CA', 'C', 'O', 'OXT'}

def read(directory):
    return parser.get_structure('pose', directory/'model.pdb')[0]

def hc(chain):
    return [atom for atom in chain.get_atoms() if atom.element not in ('H', 'D')]

def coord(atoms):
    return np.asarray([atom.coord for atom in atoms])

def key(atom):
    return (atom.parent.parent.id, atom.parent.id[1], atom.parent.resname, atom.name)

def clashes(binder, atom_target, distance):
    return {(key(binder[i]), key(atom_target[j])) for i,j in zip(*(distance < 1.5).nonzero())}

def paired_pae(pae, maps, tag, active):
    a, b = maps
    values = pae[np.ix_(a,b)][active]
    r = dict(direction=tag, count=int(values.size), below10=int((values<10).sum()))
    if values.size:
        r.update(median_A=float(np.median(values)), p90_A=float(np.quantile(values,.9)))
    return r

def observed(folder):
    model = read(folder)
    if model['D'][30].resname != 'ARG':
        return {'binder_residue_30': model['D'][30].resname}
    binder = hc(model['D'])
    arg = model['D'][30]
    arg_side = [a for a in arg if a.name not in backbone]
    p = np.load(folder/'confidence-native.npz')['pae_angstrom']
    info = {}
    for index, letter in enumerate('ABC'):
        chain = model[letter]
        tyr = chain[117]
        assert tyr.resname == 'TYR'
        atom_target = hc(chain)
        all_dist = cdist(coord(binder),coord(atom_target))
        arg_tyr = cdist(coord(arg_side),coord(hc(tyr)))
        mask = cdist(coord([r['CA'] for r in model['D']]),coord([r['CA'] for r in chain])) < 8.
        a = np.arange(3*target_length,len(p))
        b = np.arange(index*target_length,(index+1)*target_length)
        local_mask = np.zeros_like(mask)
        for i,j in zip(*(all_dist < 4.5).nonzero()):
            r1,r2=binder[i].parent.id[1],atom_target[j].parent.id[1]
            if 28<=r1<=32 and 115<=r2<=119:
                local_mask[r1-1,r2-1]=True
        info[letter] = {
            'arg30_CA_to_Tyr117_CA_A':float(np.linalg.norm(arg['CA'].coord-tyr['CA'].coord)),
            'arg30_NH1_to_Tyr117_OH_A':float(np.linalg.norm(arg['NH1'].coord-tyr['OH'].coord)),
            'arg30_sidechain_to_Tyr117_min_A':float(arg_tyr.min()), 'all_atoms_min_A':float(all_dist.min()),
            'hard_overlaps':sorted(clashes(binder,atom_target,all_dist)),
            'short_heavy_below_2_2A':[
                dict(binder=key(binder[i]),target=key(atom_target[j]),distance_A=float(all_dist[i,j]))
                for i,j in zip(*(all_dist<2.2).nonzero())],
            'arg30_tyr117_point_pair_PAE_A':[float(p[a[29],b[116]]),float(p[b[116],a[29]])],
            'whole_chain_actual_contacts':int(mask.sum()),
            'local_contact_pae':[paired_pae(p,(a,b),f'D→{letter}',local_mask),
                                 paired_pae(p,(b,a),f'{letter}→D',local_mask.T)]}
    torsions = {}
    for label,r,names in [('arg',arg,['N','CA','CB','CG','CD','NE','CZ']),
                          ('tyr',model[min(info,key=lambda l:info[l]['arg30_sidechain_to_Tyr117_min_A'])][117],
                           ['N','CA','CB','CG','CD1'])]:
        torsions[label] = [math.degrees(calc_dihedral(*(r[x].get_vector() for x in names[i:i+4])))
                           for i in range(len(names)-3)]
    return dict(chains=info, physical_neighbor=min(info,key=lambda l:info[l]['arg30_sidechain_to_Tyr117_min_A']),
                sidechain_torsion_degrees=torsions)

def rotate(x, anchor, axis_end, degrees):
    z = axis_end-anchor
    z /= np.linalg.norm(z)
    v = x-anchor
    theta = math.radians(degrees)
    return anchor + v*math.cos(theta) + np.cross(z,v)*math.sin(theta) + (v@z)[:,None]*z*(1-math.cos(theta))

def torsion_options(residue, primary, secondary):
    atoms = list(residue.get_atoms())
    names = [a.name for a in atoms]
    base = coord(atoms).astype(float)
    for outer in range(-180,180,30):
        for inner in range(-180,180,30):
            xyz = base.copy()
            for delta,(previous,axis,downstream) in [(outer,primary),(inner,secondary)]:
                take = [names.index(atom) for atom in downstream]
                xyz[take] = rotate(xyz[take],xyz[names.index(previous)],xyz[names.index(axis)],delta)
            yield (outer,inner),dict(zip(names,xyz))

def ablation(directory, neighbor):
    model = read(directory)
    arg,tyr = model['D'][30],model[neighbor][117]
    binder = hc(model['D'])
    target = [atom for c in model if c.id!='D' for atom in hc(c)]
    binder_base,target_base = coord(binder),coord(target)
    bpos = {a.name:i for i,a in enumerate(binder) if a.parent is arg}
    tpos = {a.name:i for i,a in enumerate(target) if a.parent is tyr}
    env_b = np.where(np.linalg.norm(binder_base-arg['CB'].coord,axis=1) < 14.)[0]
    env_t = np.where(np.linalg.norm(target_base-tyr['CB'].coord,axis=1) < 14.)[0]
    if not set(bpos.values())<=set(env_b) or not set(tpos.values())<=set(env_t):
        raise ValueError('Ablation neighborhood insufficient')
    local_b, local_t = [binder[i] for i in env_b], [target[i] for i in env_t]
    lb0,lt0 = binder_base[env_b],target_base[env_t]
    bpos = {a.name:i for i,a in enumerate(local_b) if a.parent is arg}
    tpos = {a.name:i for i,a in enumerate(local_t) if a.parent is tyr}
    original = cdist(lb0,lt0)
    base_hard = clashes(local_b,local_t,original)
    def residue_contacts(dist):
        return {(local_b[i].parent.id[1],local_t[j].parent.id[1]) for i,j in zip(*(dist<4.5).nonzero())
                if local_t[j].parent.parent.id==neighbor}
    base_contacts = residue_contacts(original)
    def full_neighbor_contacts(bcoords,tcoords):
        dist=cdist(bcoords,tcoords)
        return {(binder[i].parent.id[1],target[j].parent.id[1]) for i,j in zip(*(dist<4.5).nonzero())
                if target[j].parent.parent.id==neighbor}
    original_full = full_neighbor_contacts(binder_base,target_base)
    def candidates(res,pos,xyz,prim,second):
        chosen = sorted(set(prim[2]+second[2]))
        moving = [pos[n] for n in chosen]
        separate = [i for i in range(len(xyz)) if i not in pos.values()]
        existing_self = cdist(xyz[moving],xyz[separate]) < 1.8
        options = {}
        for degrees,change in torsion_options(res,prim,second):
            moved = xyz.copy()
            moved[moving] = [change[n] for n in chosen]
            new_self = (cdist(moved[moving],xyz[separate])<1.8)&~existing_self
            if not new_self.any():
                options[degrees] = moved
        return options
    rots_b = candidates(arg,bpos,lb0,('CB','CG',['CD','NE','CZ','NH1','NH2']),('CD','NE',['CZ','NH1','NH2']))
    rots_t = candidates(tyr,tpos,lt0,('CA','CB',['CG','CD1','CD2','CE1','CE2','CZ','OH']),('CB','CG',['CD1','CD2','CE1','CE2','CZ','OH']))
    zero = (0,0)
    b_changed = [angles for angles in rots_b if angles != zero]
    t_changed = [angles for angles in rots_t if angles != zero]
    experiments = {'original':([zero],[zero]),'arg30_only':(b_changed,[zero]),
                   'tyr117_only':([zero],t_changed), 'both':(b_changed,t_changed)}
    nearest_all = cdist(binder_base,target_base)
    outside = np.ones_like(nearest_all,dtype=bool)
    outside[np.ix_(env_b,env_t)] = False
    outside_min = nearest_all[outside].min()
    outside_overlaps = int((nearest_all[outside]<1.5).sum())
    reports = {}
    for mode,(angles_b,angles_t) in experiments.items():
        best = None
        for b in angles_b:
            for t in angles_t:
                distance = cdist(rots_b[b],rots_t[t])
                hard = clashes(local_b,local_t,distance)
                contacts = residue_contacts(distance)
                retained = len(base_contacts&contacts)
                # Prefer clearance without introducing short contacts, then preserve adjacent-protomer contacts.
                rank = (len(hard)+outside_overlaps,int((distance<2.1).sum()),-retained,sum(map(abs,b+t)))
                if best is None or rank<best[0]:
                    best = (rank,b,t,distance,hard,retained)
        rank,b,t,distance,hard,retained = best
        actual_b,actual_t=binder_base.copy(),target_base.copy()
        actual_b[env_b],actual_t[env_t]=rots_b[b],rots_t[t]
        full_dist=cdist(actual_b,actual_t)
        full_hard=clashes(binder,target,full_dist)
        reference_hard=clashes(binder,target,nearest_all)
        final_full=full_neighbor_contacts(actual_b,actual_t)
        rotated = read(directory)
        rb,rt = rotated['D'][30],rotated[neighbor][117]
        for atom in rb:
            atom.coord = rots_b[b][bpos[atom.name]].copy()
        for atom in rt:
            atom.coord = rots_t[t][tpos[atom.name]].copy()
        s = ShrakeRupley(n_points=100)
        s.compute(rotated)
        complex_sasa = {key(atom):float(atom.sasa) for atom in [rb['NE'],rb['NH1'],rb['NH2'],rt['OH']]}
        for chain in (rotated['D'],rotated[neighbor]):
            s.compute(chain)
        losses = []
        for atom in (rb['NE'],rb['NH1'],rb['NH2'],rt['OH']):
            k=key(atom)
            losses.append(dict(atom=k,complex_A2=complex_sasa[k],isolated_chain_A2=float(atom.sasa),
                               delta_buried_A2=float(atom.sasa-complex_sasa[k])))
        reports[mode]=dict(arg30_offsets_degrees=b,tyr117_offsets_degrees=t, configurations_tested=len(angles_b)*len(angles_t),
                           min_crosschain_heavy_A=float(full_dist.min()),
                           hard_overlap_total=len(full_hard),new_hard=sorted(full_hard-reference_hard),
                           removed_hard=sorted(reference_hard-full_hard),neighbor_local_contacts_retained=retained,
                           neighbor_contacts_retained=len(original_full&final_full),neighbor_contacts_denominator=len(original_full),
                           neighbor_local_contacts_denominator=len(base_contacts),local_polar_SASA=losses)
    return reports

def main():
    folders={f'prior_{s}':branches/f'seed{s}'/tail for s in (72,73,74)}
    folders['original_75']=old75/'seed75'/tail
    for seed in (75,78,79):
        d=work/'inference'/f'seed{seed}'/tail
        if (d/'result.json').is_file():folders[f'new_{seed}']=d
    details={ident:observed(directory) for ident,directory in folders.items()}
    out={'coordinates':{ident:str(directory) for ident,directory in folders.items()},'raw':details}
    if '--ablation' in sys.argv:
        out['fixed_backbone_ablation']=ablation(folders['original_75'],details['original_75']['physical_neighbor'])
        out['ablation_note']='Geometry-only torsion perturbations at 30 degree sampling, without energetic ranking, prediction, or advancement.'
    (work/('geometry-audit.json' if '--ablation' in sys.argv else 'geometry-observed.json')).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    main()

import json
from pathlib import Path
import sys
from Bio.PDB import PDBParser, MMCIFParser
from scipy.spatial.distance import cdist
import numpy as np

work=Path(__file__).resolve().parent
project=work.parents[2]
root=project/'evaluations/two-track-calibration-20261125/independent'
target=root/'IL7RA'
sys.path.insert(0,str(root))
from screen import residue_map, ca, seq
pdb=PDBParser(QUIET=True)
cif=MMCIFParser(QUIET=True)

def stats(raw, contacts):
    if not contacts:
        return dict(n=0,support_below_10=0,median_A=None,p90_A=None)
    block=np.array([raw[i,j] for i,j in sorted(contacts)])
    return dict(n=len(block),support_below_10=int((block<10).sum()),
                median_A=float(np.median(block)),p90_A=float(np.quantile(block,.90)))

def contact_stats(ad, da, contacts):
    return dict(A_to_D=stats(ad,contacts),D_to_A=stats(da,contacts))

def result(cid):
    folder=target/'seed61'/cid
    p=pdb.get_structure(cid,folder/'model.pdb')[0]
    ca_target=ca(p['A'])
    ca_binder=ca(p['D'])
    z=np.load(folder/'confidence-native.npz')['pae_angstrom']
    assert z.shape==(219+len(ca_binder),)*2
    ad,da=z[:219,219:],z[219:,:219].T
    observed=set(zip(*np.where(cdist(ca_target,ca_binder)<8)))
    return p,ad,da,observed

main='il7_long_design_7_1'
anchor, a, d, c=result(main)
control=dict(candidate=main,
             predicted_contacts=contact_stats(a,d,c),
             whole_support=dict(A_to_D=int((a<10).sum()),D_to_A=int((d<10).sum()),total_per_direction=int(a.size)))
analysis=[]
for row in json.loads((target/'nominees.json').read_text()):
    cid=row['id']
    pred,ad,da,observed=result(cid)
    original=cif.get_structure(cid,row['source'])[0]
    binder=original[row['binder_chain']]
    receptor,=[chain for chain in original if chain is not binder]
    assert seq(binder)==seq(pred['D'])
    mapping=residue_map(seq(pred['A']),receptor)
    inverse={v:k for k,v in mapping.items()}
    designed={(inverse[i],j) for i,j in zip(*np.where(cdist(ca(receptor),ca(binder))<8))}
    actual={z for z in observed if z[0] in mapping}
    retained=actual&designed
    report=dict(candidate=cid,
                designed_contacts_in_prediction_PAE=contact_stats(ad,da,designed),
                retained_contacts_in_prediction_PAE=contact_stats(ad,da,retained),
                lost_contacts_in_prediction_PAE=contact_stats(ad,da,designed-actual),
                gained_contacts_in_prediction_PAE=contact_stats(ad,da,actual-designed),
                contact_recall=len(retained)/max(1,len(designed)),
                contact_precision=len(retained)/max(1,len(actual)),
                whole_support=dict(A_to_D=int((ad<10).sum()),D_to_A=int((da<10).sum()),
                                   total_per_direction=int(ad.size)))
    analysis.append(report)
output=dict(source='two-track-calibration-20261125/independent/IL7RA/seed61',
     target_Ca_binder_Ca_cutoff_A=8, ipSAE_PAE_support_cutoff_A=10, control=control,candidates=analysis)
(work/'property-review/archived-low-directional-pae.json').write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps(output))

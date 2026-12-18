from pathlib import Path
import sys, os, json, hashlib, time, inspect, argparse, traceback
r=Path(__file__).resolve().parent
cfg=json.loads((r/'pair-config.json').read_text())
sys.path.insert(0,cfg['vendor'])
os.environ.setdefault('XLA_PYTHON_CLIENT_PREALLOCATE','false')
os.environ.setdefault('TF_FORCE_UNIFIED_MEMORY','0')
os.environ.setdefault('TF_CPP_MIN_LOG_LEVEL','2')
import numpy as np
import tensorflow as tf
tf.config.set_visible_devices([], 'GPU')
from colabfold.batch import generate_input_feature,mk_mock_template
from colabfold.alphafold.models import load_models_and_params
from alphafold.common import protein, residue_constants as rc
from alphafold.model import model as native
from Bio.PDB import MMCIFParser, PDBParser
from Bio.SeqUtils import seq1
from textwrap import dedent
def hashfile(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def coordinates(item):
    source=Path(item['source'])
    ref=(MMCIFParser(QUIET=True) if source.suffix=='.cif' else PDBParser(QUIET=True)).get_structure('guess',source)[0]
    ordered=[a for c in ('A',item['binder_chain']) for a in ref[c] if 'CA' in a]
    result=np.zeros((len(ordered),37,3),np.float16)
    for i,residue in enumerate(ordered):
        for atom in residue:
            if atom.name in rc.atom_order:
                result[i,rc.atom_order[atom.name]]=atom.coord
        required='CA' if seq1(residue.resname)=='G' else 'CB'
        if required=='CB' and 'CB' not in residue:
            n,ca,c=(residue[name].coord for name in ('N','CA','C'))
            b=ca-n
            direction=c-ca
            result[i,rc.atom_order['CB']]=ca-0.58273431*np.cross(b,direction)+0.56802827*b-0.54067466*direction
        else:
            assert required in residue,(i,required,source)
    assert np.isfinite(result).all()
    return result
parser=argparse.ArgumentParser()
parser.add_argument('--preflight',action='store_true')
parser.add_argument('--only')
args=parser.parse_args()
target=Path(cfg['target_fasta']).read_text().splitlines()[1].strip()
msa=Path(cfg['target_msa']).read_text()
assert hashfile(cfg['target_msa'])==cfg['target_msa_sha256']=='c4630ca68e05214c08207c09e0913d788d6e05f8a0a7a52c9d615281c004ecba'
assert sum(x.startswith('>') for x in msa.splitlines())==535
assert hashfile(inspect.getfile(native))==cfg['vendor_model_sha256']
source=dedent(inspect.getsource(native.RunModel.predict))
needle='  def run(key, feat, prev):'
assert source.count(needle)==1 and source.count('callback: Any = None)')==1
modified=source.replace('callback: Any = None)','callback: Any = None, initial_positions=None)').replace(needle,'  if initial_positions is not None:\n      assert initial_positions.shape == (L, 37, 3)\n      prev["prev_pos"] = initial_positions.astype(np.float16, copy=True)\n\n'+needle)
namespace={}
exec(compile(modified,'<native predict with initial prev_pos>','exec'),native.__dict__,namespace)
paired_predict=namespace['predict']
weight=Path(cfg['weights'])/'params/params_model_1_multimer_v3.npz'
preflight=dict(predict_adapter_sha256=hashlib.sha256(modified.encode()).hexdigest(),checkpoint_sha256=hashfile(weight),candidates={})
if not args.preflight:
    import jax
    assert any(x.platform=='gpu' for x in jax.devices())
    models=load_models_and_params(num_models=1,use_templates=False,num_recycles=6,recycle_early_stop_tolerance=0.0,num_ensemble=1,model_order=[1],model_type=cfg['model_type'],data_dir=Path(cfg['weights']),stop_at_score=100.0,rank_by='multimer',max_seq=508,max_extra_seq=2048,use_cluster_profile=True,use_bfloat16=True,use_dropout=False,save_all=False)
    name,runner,params=models[0]
    runner.params=params
for item in cfg['candidates']:
    sid=item['id']
    if args.only and sid!=args.only:continue
    seq=item['sequence']
    features,_=generate_input_feature([target,seq],[1,1],[msa,f'>binder\n{seq}\n'],None,[mk_mock_template(target),mk_mock_template(seq)],True,cfg['model_type'],508)
    assert ''.join(rc.restypes_with_x[int(x)] for x in features['aatype'])==target+seq
    assert np.array_equal(features['asym_id'],np.repeat([1,2],[219,len(seq)]))
    assert not np.any(features['template_all_atom_mask'])
    numeric={k:v for k,v in features.items() if isinstance(v,np.ndarray) and v.dtype.kind in 'biuf'}
    signature=hashlib.sha256()
    for key,v in sorted(numeric.items()):
        signature.update(str((key,v.shape,str(v.dtype))).encode())
        signature.update(v.tobytes())
    guess=coordinates(item)
    audit=dict(candidate_id=sid,feature_sha256=signature.hexdigest(),guess_sha256=hashlib.sha256(guess.tobytes()).hexdigest(),msa_shape=features['msa'].shape,template_atom_mask_sum=float(features['template_all_atom_mask'].sum()),guess_shape=guess.shape,checkpoint_sha256=preflight['checkpoint_sha256'],adapter_sha256=preflight['predict_adapter_sha256'])
    preflight['candidates'][sid]=audit
    if args.preflight:continue
    for condition in cfg['conditions']:
        out=r/'af2-pair'/sid/condition
        out.mkdir(parents=True,exist_ok=True)
        if (out/'summary.json').exists() and json.loads((out/'summary.json').read_text())['status']=='complete':continue
        settings=dict(audit,condition=condition,seed=cfg['seed'],model=name,device=str(jax.devices()[0]),config_sha256=hashfile(r/'pair-config.json'),initial_guess_source=item['source'] if condition=='initial_guess' else None,nominal_recycles=6)
        write(out/'settings.json',settings)
        started=time.monotonic()
        trace=[]
        def callback(result,recycle):
            trace.append(dict(recycle=int(recycle),iptm=float(result['iptm']),binder_pLDDT=float(np.mean(result['plddt'][219:]))))
            write(out/'trace.json',trace)
        try:
            prediction,actual=paired_predict(runner,numeric,random_seed=cfg['seed'],callback=callback,initial_positions=guess if condition=='initial_guess' else None)
            pae=np.asarray(prediction['predicted_aligned_error'],np.float32)
            pl=np.asarray(prediction['plddt'],np.float32)
            mask=np.asarray(prediction['structure_module']['final_atom_mask'])
            assert pae.shape==(len(pl),len(pl)) and np.isfinite(pae).all()
            result=protein.from_prediction(features=features,result=prediction,b_factors=pl[:,None]*mask,remove_leading_feature_dimension=False)
            (out/'model.pdb').write_text(protein.to_pdb(result))
            np.savez_compressed(out/'confidence.npz',pae_angstrom=pae,plddt=pl)
            row=dict(settings,status='complete',seconds=time.monotonic()-started,actual_recycles=int(actual),iptm=float(prediction['iptm']),binder_pLDDT=float(pl[219:].mean()))
        except Exception as e:
            row=dict(settings,status='failed',seconds=time.monotonic()-started,error=repr(e),traceback=traceback.format_exc())
        write(out/'summary.json',row)
        print(json.dumps(row),flush=True)
        if row['status']=='failed':raise RuntimeError(row['error'])
if args.preflight:write(r/'pair-preflight.json',preflight)

from pathlib import Path
import importlib.util
import json
import subprocess

work=Path(__file__).resolve().parent
source=importlib.util.spec_from_file_location('launcher',work/'launch-px.py')
module=importlib.util.module_from_spec(source)
source.loader.exec_module(module)
cmd, env, _=module.config()
env['CUDA_VISIBLE_DEVICES']=''
compile_target=work/'input-check'
compile_target.mkdir(exist_ok=True)
prelude=cmd[2].split(';from pxdesign.runner.cli import cli;cli()',1)[0]
assert prelude!=cmd[2]
verify = r"""
from pathlib import Path
import json, sys
from pxdesign.utils.infer import convert_to_bioassembly_dict, get_configs
from pxdesign.utils.inputs import process_input_file
root=Path(sys.argv[1])
dest=Path(sys.argv[2])
chosen=int(sys.argv[3])
conf=get_configs(['--input_json_path',str(root/'pilot.json'),'--dump_dir',str(dest),
                  '--seeds',str(chosen),'--N_sample','2','--use_msa','False'])
assert list(conf.seeds)==[chosen] and int(conf.sample_diffusion.N_sample)==2 and not conf.use_msa
standard=process_input_file(conf.input_json_path,out_dir=str(dest))
rows=json.loads(Path(standard).read_text())
assert len(rows)==2
checks=[]
for item in rows:
    before=dict(item['hotspot'])
    convert_to_bioassembly_dict(item,str(dest))
    updated=item['hotspot']
    assert len(updated)==1 and sorted(next(iter(updated.values())))==[118,120,171,174], updated
    assert Path(item['condition']['structure_file']).is_file()
    checks.append({'input':item['name'],'before':before,'converted':updated,
                  'target_conditions':item['condition']['filter']})
(dest/'input-compile-report.json').write_text(json.dumps({'seed':chosen,'checks':checks},indent=2)+'\n')
"""
script=prelude+'\n'+verify
pinned=module.protocol['diffusion_seed']
with (compile_target/'dry-run.log').open('w') as log:
    subprocess.run([cmd[0],'-c',script,str(work),str(compile_target),str(pinned)],
                   env=env,cwd=module.prior/'source',stdout=log,stderr=subprocess.STDOUT,check=True)
print((compile_target/'input-compile-report.json').read_text())


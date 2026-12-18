"""Compare CPU diagnostics on untouched historical structural artifacts."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
SELECTION=[
 ("tl_prospective_fixed_2","61", "independent/TL1A"),
 ("tl_fixed2_next_a53e","62","TL1A-interface"),
 ("tl_fixed2_next_a53q","62","TL1A-interface"),
 ("tl1a_c25_boltz_design_0_1","61","independent/TL1A"),
 ("tl1a_c25_boltz_design_3_1","61","independent/TL1A"),
 ("il7_long_design_3_1","55","il7ra-holdout"),
 ("il7_independent_surface_f847376e8d","63","IL7RA-surface"),
 ("il7ra_c25_boltz_design_2_1","61","independent/IL7RA"),
 ("il7ra_c25_boltz_design_3_1","61","independent/IL7RA"),
]

def read(p,sep):
    with p.open(newline="") as f:
        return list(csv.DictReader(f,delimiter=sep))

def command(args,dest,log,env):
    with (dest/log).open("w") as out:
        subprocess.run(args,stdout=out,stderr=subprocess.STDOUT,cwd=dest,env=env,check=True)

def main():
    archive=read(HERE.parent/"archive-bundles.tsv","\t")
    output=HERE/"archival-proxy-regression"
    output.mkdir(exist_ok=True)
    env={**os.environ, "PYTHONPATH":str(HERE/"IPSAE2/src")+":"+str(HERE/"pydeps"),
         "PYTHONDONTWRITEBYTECODE":"1","OMP_NUM_THREADS":"1",
         "MPLCONFIGDIR":str(HERE/"mpl-cache")}
    report=[]
    for cid,seed,search in SELECTION:
        m,=[r for r in archive if r["id"]==cid and r["seed"]==seed and search in r["path"]]
        src=(ROOT/m["path"]).parent
        dest=output/f"{cid}-s{seed}"
        dest.mkdir(exist_ok=True)
        flags=["--group","A+B+C"] if m["target"]=="TL1A" else []
        command([sys.executable,"-m","ipsae","--pae-key","pae_angstrom","--pae-cutoff","10",
            "--all-pairs",*flags,"--output-file",str(dest/"ipsae2.tsv"),str(src/"model.pdb"),
            str(src/"confidence-native.npz")],dest,"ipsae2.log",env)
        command([str(HERE/"Pinc/Pinc"),str(src/"confidence.json"),str(src/"model.pdb"),
            "--results",str(dest)],dest,"pinc.log",env)
        v=read(dest/"ipsae2.tsv","\t")
        singles=[x for x in v if x["chn2"]=="D" and x["chn1"] in "ABC"]
        assert len(singles)==(3 if m["target"]=="TL1A" else 1)
        p=read(dest/"model_Pinc.csv",",")
        pinc=[r for r in p if "D" in (r["chain1"],r["chain2"])]
        n=m["target"]=="TL1A"
        merged=([min(float(x["ipsae12"]),float(x["ipsae21"])) for x in v
                 if x["chn1"]=="A+B+C" and x["chn2"]=="D"] if n else [])
        score=float(m["best_pair_min"])
        candidate=dict(candidate=cid,seed=int(seed),path=m["path"],old_local_best_pair_min=score,
           ipsae2_best_pair_min=max(min(float(x["ipsae12"]),float(x["ipsae21"])) for x in singles),
           ipsae2_merged_min=merged[0] if len(merged)==1 else None,
           pinc_best_symmetric=float(max(float(r["Pinc"]) for r in pinc)),
           pinc_worst_symmetric=float(min(float(r["Pinc"]) for r in pinc)),
           ipsae2_best_pair_max=max(float(x["ipsae"]) for x in singles))
        report.append(candidate)
    with (HERE/"regression-summary.tsv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(report[0]),delimiter="\t")
        w.writeheader()
        w.writerows(report)
    meta=dict(results=report,ipsae2_source=subprocess.check_output(["git","rev-parse","HEAD"],cwd=HERE/"IPSAE2",text=True).strip(),
              pinc_source=subprocess.check_output(["git","rev-parse","HEAD"],cwd=HERE/"Pinc",text=True).strip(),
              notes=["Pinc is an AlphaFold-calibrated auxiliary comparison; no official use or ESMFold2 probability calibration inferred.",
                     "ipSAE2 values reflect its own pair handling and contact definitions. Existing separately recorded direction-minimum decision thresholds remain in use.",
                     "Near-contact confidence can coexist with a hard clash. Retain physical geometry gates."])
    (HERE/"regression-summary.json").write_text(json.dumps(meta,indent=2)+"\n")
    print(json.dumps({"completed":len(report),"all_cpu":True}))

if __name__=="__main__":
    main()

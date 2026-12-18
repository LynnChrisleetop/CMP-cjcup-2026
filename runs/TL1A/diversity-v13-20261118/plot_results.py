from pathlib import Path
import json,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
r=Path(__file__).resolve().parent
records=json.loads((r/'independent-prediction-review.json').read_text())['records']
order=['d20_v12_02','d20_v12_07','alt80_design_3_0','alt80_mpnn_3_0_t0_s1','alt80_consensus_01','alt80_consensus_02','alt80_consensus_03','alt80_contact_01']
labels=['V12 main','V12 backup','New scaffold / native IFold','New scaffold / full MPNN','New scaffold / P59E','New scaffold / R60E','New scaffold / P59E+R60E','New scaffold / R60A']
fig,ax=plt.subplots(figsize=(10,5.6),layout='constrained')
colors={'AF2':'#2864a7','OF3':'#d57a22'}
for i,sid in enumerate(order):
 for engine,shift,marker in [('AF2',-.13,'D'),('OF3',.13,'o')]:
  vals=[x['binder_pair_ipSAE_10'] for x in records if x['id']==sid and x['engine']==engine]
  if not vals:continue
  y=i+shift;ax.plot([min(vals),max(vals)],[y,y],color=colors[engine],lw=2,alpha=.55)
  jitter=np.linspace(-.035,.035,len(vals))
  ax.scatter(vals,y+jitter,s=38,color=colors[engine],marker=marker,label=engine if i==0 else None,zorder=3)
  ax.scatter([np.mean(vals)],[y],marker='|',s=120,color='black',zorder=4)
ax.set_yticks(range(len(order)),labels);ax.invert_yaxis();ax.set_xlim(-.015,.8);ax.set_xticks(np.arange(0,.81,.1))
ax.set_xlabel('Binder-target ipSAE, PAE / distance cutoffs 10 / 10 A')
ax.set_title('TL1A V13: replicate confidence, with locked V12 controls',loc='left',fontsize=13)
ax.grid(axis='x',alpha=.2);ax.spines[['top','right']].set_visible(False);ax.legend(loc='lower right',frameon=False)
fig.text(.01,-.015,'Points: AF2 models 1/3 or OF3 seeds. Lines show observed range, not confidence intervals.\nEach point is the maximum binder pair over three target copies. Black tick = mean. Scores are not affinity.',fontsize=9)
out=r/'plots';out.mkdir(exist_ok=True)
fig.savefig(out/'ipSAE-replicates.png',dpi=180,bbox_inches='tight');fig.savefig(out/'ipSAE-replicates.svg',bbox_inches='tight');plt.close(fig)
with (out/'ipSAE-replicates.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=['id','engine','replicate','binder_pair_ipSAE_10','binder_pair_ipSAE_15','binder_pLDDT']);w.writeheader()
 for x in records:
  if x['id'] in order:w.writerow({k:x[k] for k in w.fieldnames})
print('plot records',sum(x['id'] in order for x in records))

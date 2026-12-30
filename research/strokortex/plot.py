from pathlib import Path
import csv,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
P=Path(__file__).resolve().parent
out=P/'output'
s=json.loads((out/'summary.json').read_text('utf8'))
data=[]
for k,label in [('raw','Full response'),('centred','Target-centred')]:
 for met in ['mean_cosine','top1']:
  x=k+'_'+met;n=s['randomisation'][x]
  data.append({'analysis':label,'metric':met,'matched':s['results'][x],'permuted_mean':n['mean'],'permuted_q025':n['q025'],'permuted_q975':n['q975'],'p_nominal_one_sided':n['p_one_sided'],'permutations':10000,'targets':33,'genes':15146})
with (out/'Figure_S7_panel_data.csv').open('w',encoding='utf8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
plt.rcParams.update({'font.family':'Arial','font.size':8.0,'axes.labelsize':8.2,'axes.titlesize':9,'svg.fonttype':'none','pdf.fonttype':42,'axes.linewidth':0.7})
fig,axs=plt.subplots(1,2,figsize=(7.35,3.7),gridspec_kw={'wspace':0.30})
plt.subplots_adjust(left=.095,right=.985,top=.65,bottom=.23)
for i,(met,ylabel) in enumerate([('mean_cosine','Mean cross-condition cosine'),('top1','Correct top-1 matches (of 33)')]):
 ax=axs[i]
 rs=[r for r in data if r['metric']==met]
 for j,r in enumerate(rs):
  x=j
  ax.errorbar(x-.11,r['permuted_mean'],yerr=[[r['permuted_mean']-r['permuted_q025']],[r['permuted_q975']-r['permuted_mean']]],fmt='o',ms=4,color='#788895',capsize=3,lw=1,label='Permuted labels' if j==0 else None)
  ax.scatter(x+.11,r['matched'],s=35,color='#087f78',zorder=3,label='Matched labels' if j==0 else None)
 ax.axhline(0,color='#cccccc',lw=.6)
 ax.set_xticks([0,1],['Full','Target-centred'])
 ax.set_ylabel(ylabel)
 ax.spines[['top','right']].set_visible(False)
 ax.tick_params(axis='both',colors='black',width=.7)
 ax.text(-.16,1.18,'AB'[i],transform=ax.transAxes,fontsize=13,weight='bold')
 ax.set_title('Profile alignment' if i==0 else 'Target retrieval',loc='left',weight='bold',pad=10)
 ax.set_xlim(-.4,1.4)
 if i==0:ax.set_ylim(-.18,.49)
 else:ax.set_ylim(-1,9)
fig.text(.095,.80,'●',color='#087f78',fontsize=10)
fig.text(.117,.802,'Matched labels',fontsize=8)
fig.text(.32,.80,'●',color='#788895',fontsize=10)
fig.text(.342,.802,'Permuted labels',fontsize=8)
fig.suptitle('Cross-condition response profiling in brain-implanted GL261 tumours',x=.095,y=.975,ha='left',fontsize=11,weight='bold')
fig.text(.095,.88,'Same-study exploratory analysis · 33 targets · 15,146 shared genes',fontsize=8)
fig.text(.095,.06,'Dots show matched labels. Grey points and ranges show 10,000 label permutations (2.5th–97.5th percentiles).',fontsize=7.0)
fig.text(.095,.015,'Author-reported aggregate profiles. Query-condition centring uses all analysed targets.',fontsize=7.0)
for ext in ['pdf','svg','png']:fig.savefig(out/('Figure_S7.'+ext),dpi=260,facecolor='white')
print('plotted',len(data))

import csv,json,hashlib,math
import numpy as np
from scipy.spatial.distance import cdist
from pathlib import Path
P=Path(__file__).resolve().parent
plan=json.loads((P/'frozen_protocol.json').read_text('utf8'))
out=P/'output'
S=json.loads((out/'summary.json').read_text('utf8'))
genes=(out/'genes.txt').read_text('utf8').splitlines()
targets=sorted(plan['paired_target_files'])
def read(t,c):
 with (P/'data'/f'{t}_{c}.tsv').open(encoding='utf8') as f:
  next(f)
  return {r['gene']:float(r['log_fc']) for r in csv.DictReader(f,delimiter='\t') if r['log_fc']!='NA'}
a=np.array([[readv[g] for g in genes] for readv in [read(t,'noRT') for t in targets]])
b=np.array([[readv[g] for g in genes] for readv in [read(t,'RT') for t in targets]])
vals={}
for k,x,y in [('raw',a,b),('centred',a-a.mean(0),b-b.mean(0))]:
 m=1-cdist(x,y,metric='cosine')
 with (out/(k+'_cosine.csv')).open(encoding='utf8') as f:
  rr=list(csv.reader(f));v=np.array([[float(x) for x in row[1:]] for row in rr[1:]])
 assert rr[0][1:]==targets and [row[0] for row in rr[1:]]==targets
 delta=float(np.max(np.abs(m-v)))
 assert delta<1e-11,delta
 diag=np.diag(m)
 assert abs(float(diag.mean())-S['results'][k+'_mean_cosine'])<1e-11
 assert int(np.sum(np.argmax(m,axis=0)==np.arange(len(targets))))==S['results'][k+'_top1']
 vals[k]={'max_abs_cosine_disagreement':delta,'mean_cosine':float(diag.mean()),'top1':int(np.sum(np.argmax(m,axis=0)==np.arange(len(targets))))}
outcome={'status':'passed','method':'independent scipy cosine distance and recomputation from reduced source files','data_sha256':hashlib.sha256((out/'summary.json').read_bytes()).hexdigest(),'metrics':vals}
(out/'independent_check.json').write_text(json.dumps(outcome,indent=2),'utf8')
print(json.dumps(outcome,indent=2))

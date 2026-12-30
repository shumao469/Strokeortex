"""A second read of rank and loss tables using Python standard library distances."""
from pathlib import Path
import array,math,itertools,csv,json,collections,hashlib,sys
import numpy as np
P=Path(__file__).resolve().parent
D=P/'matched';T=P/'results'
def read(f):
    with open(f,'r',encoding='utf8') as s:return list(csv.DictReader(s))
def avg(x):return math.fsum(x)/len(x)
t=json.loads((T/'audit.json').read_text())
for filename,digest in t['files'].items():assert hashlib.sha256((T/filename).read_bytes()).hexdigest()==digest
p=(D/'panel.txt').read_text().splitlines();assert len(p)==36
g=read(D/'coverage.csv')
meta=read(D/'template_support.csv')
queries=read(T/'query.csv')
groups=read(T/'label_blocks.csv')
totals=read(T/'summary.csv')
n=len(g);K=len(p)
assert sys.byteorder=='little'
with open(D/'distance.bin','rb') as z:
    d=array.array('d');d.fromfile(z,n*(1+3*K)*32);assert z.read()==b''
assert hashlib.sha256(d.tobytes()).hexdigest()==t['dissimilarity_sha256']
ex=[]
for row in totals:
    if row['reference']!='NTC_depth' or row['level']!='class':continue
    m=['shared','same_target','shared_residual'].index(row['method'])
    records=collections.defaultdict(lambda:collections.defaultdict(list))
    for i,obs in enumerate(g):
        if obs['batch']!=row['held_batch'] or obs['level']!='class':continue
        c=[k for k,l in enumerate(p) if row['subset']=='full_36' or int(meta[i][l])>=2]
        j=p.index(obs['target'])
        if j not in c or len(c)<2:continue
        out=[]
        for rep in range(16):
            a=n*((1+3*K)*(rep*2+1)+K*m)+i
            costs=[d[a+k*n] for k in c];answer=d[a+j*n]
            base=min(costs);tie=sum(x<=base+1.e-12 for x in costs)
            pw=sum((x>answer+1.e-12)+.5*(abs(x-answer)<=1.e-12) for x in costs)-.5
            out.append([answer,pw/(len(costs)-1),(answer<=base+1.e-12)/tie,1/len(c)])
        records[obs['pool']][obs['cl']].append(list(map(avg,zip(*out))))
    a=[list(map(avg,zip(*[list(map(avg,zip(*vals))) for vals in perclass.values()]))) for perclass in records.values()]
    v=list(map(avg,zip(*a)))
    for val,k in zip(v,['model_mse','pairwise','top1','chance_top1']):ex.append(abs(float(row[k])-val))
assert len(ex)==48 and max(ex)<1.e-12
test=read(T/'randomization.csv')
null=np.load(T/'null_draws.npz')['values']
ranked=[]
for nn,t in zip(null,test):
    a=sum(x>=float(t['observed'])-1.e-12 for x in nn)
    assert len(nn)==19999 and a==int(t['exceedances'])
    ranked.append((float(t['p']),float(t['p_holm'])))
    assert abs((a+1)/20000-ranked[-1][0])<1e-9
ranked.sort()
q=0
for i,(p,a) in enumerate(ranked):
    q=max(q,min(1,p*(len(ranked)-i)))
    assert abs(q-a)<1.e-12
d=dict(checked_scalar_values=len(ex),max_gap=max(ex),randomization_and_holm_checks=len(test))
(P/'crosscheck.json').write_text(json.dumps(d,indent=2))
print(d)

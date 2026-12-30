"""Post hoc transfer of sealed whole-profile predictions between reference definitions."""
from pathlib import Path
import csv,numpy as np,json,collections,hashlib
P=Path(__file__).resolve().parent
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(p,L):
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(L[0]));w.writeheader();w.writerows(L)
def stats(L):
    def avg(k):
        return np.mean([np.mean([r[k] for r in L if r['library']==h]) for h in sorted({r['library'] for r in L})])
    z=avg('zero');m=avg('model')
    return dict(zero=z,model=m,gain_pct=100*(1-m/z),pred_energy=avg('pred_energy'),twice_inner=avg('twice_inner'),zero_templates=sum(r['cancelled'] for r in L))
res=[]
for stage in ('p14','p4','e14'):
    o=P/stage
    receipt=json.loads((o/'seal.json').read_text())
    with (o/'sealed.npy').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==receipt['predictions']
    Y=np.load(o/'sealed.npy',mmap_mode='r',allow_pickle=False)
    fields=[k not in receipt['excluded'] for k in (o/'features.txt').read_text().splitlines()]
    raw=np.memmap(o/'counts1.bin',mode='r',dtype='<f8').reshape(-1,len(fields))
    v={r['sample']:np.log1p(x[fields]/x.sum()*10000) for x,r in zip(raw,read(o/'units1.csv'))}
    index=collections.defaultdict(dict)
    for y,r in zip(Y,read(o/'losses.csv')):
        if r['population']=='ALL' and r['split']=='library_target':
            z=v[r['sample']]-np.mean([v[s] for s in r['controls'].split('|')],axis=0)
            assert abs(np.mean((z-y)**2)-float(r['model']))<1e-12
            index[r['sample']][r['reference']]=(y,z,r['library'])
    for tr in 'ABC':
        for ev in 'ABC':
            obs=[]
            for s,d in index.items():
                y=d[tr][0];z=d[ev][1]
                obs.append(dict(library=d[ev][2],zero=np.mean(z**2),model=np.mean((z-y)**2),pred_energy=np.mean(y**2),twice_inner=2*np.mean(z*y),cancelled=int(np.max(abs(y))<1e-13)))
            r=stats(obs)
            assert abs(r['zero']+r['pred_energy']-r['twice_inner']-r['model'])<1e-12
            res.append(dict(stage=stage,training=tr,evaluation=ev,n=len(obs),**r))
save(P/'reference_cross.csv',res)

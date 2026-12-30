"""Held-group contrast discrimination. Requires cortex/prepare.py outputs."""
import csv, json, sys, os, hashlib, datetime, time
from pathlib import Path
from collections import defaultdict
from statistics import fmean
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'cortex'))
from prepare import np, FILES, MARKS, TARGET, hashfile
from scipy.spatial.distance import cdist
if not __debug__:raise RuntimeError('Use Python with assertions')
def groups(rows,key):
    out=defaultdict(list)
    for r in rows:out[r[key]].append(r)
    return out
def average(rows,field,keys=('group','batch','marker')):
    if not keys:return fmean(r[field] for r in rows)
    return fmean(average(v,field,keys[1:]) for v in groups(rows,keys[0]).values())
def dump(path,rows):
    with path.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
def main(src,out):
    start=time.monotonic()
    out.mkdir(exist_ok=False,parents=True)
    hashes={p.name:hashfile(p) for p in (P/'score.py',P/'protocol.md',P.parent/'cortex/prepare.py',P.parent/'cortex/sources.json',P.parent/'cortex/guide_map.tsv')}
    (out/'start.json').write_text(json.dumps(dict(time=datetime.datetime.now().astimezone().isoformat(),files=hashes),indent=2))
    panels={}
    for b in FILES:
        with np.load(src/(b+'.npz'),allow_pickle=False) as f:
            ids,vec=f['ids'],f['profiles']
            assert vec.shape==(len(ids),32254) and np.isfinite(vec).all()
            for m in range(len(MARKS)):
                raw=[{int(j):v for (a,h,j),v in zip(ids,vec) if a==mode and h==m} for mode in (0,1)]
                q=sorted(raw[1])
                if len(q)<3:continue
                panels[b,m]=q,[np.stack([v[j] for j in q]) for v in raw]
    assert len(panels)==31 and sum(len(v[0]) for v in panels.values())==303
    rows=[];sums=[];err=0
    for scheme in ('batch','prefix'):
        label={b:b if scheme=='batch' else v['prefix'] for b,v in FILES.items()}
        for a,arm in enumerate(('broad','joint')):
            unit={}
            for bm,(q,data) in panels.items():
                v=data[a];c=v.mean(0)
                unit[bm]={-1:c,**dict(zip(q,v-c))}
            for (b,m),(q,data) in panels.items():
                train=[u for (t,h),u in unit.items() if h==m and label[t]!=label[b]]
                def component(j):
                    x=[u[j] for u in train if j in u]
                    return np.mean(x,0) if len(x)>=2 else np.zeros(32254)
                y=data[a];shared=np.tile(component(-1),(len(q),1))
                specific=shared+np.stack([component(j) for j in q])
                for method,x in [('zero',np.zeros_like(y)),('shared',shared),('residual_plus_shared',specific)]:
                    d=cdist(x,y,metric='euclidean')
                    dd=np.sum(x*x,1)[:,None]+np.sum(y*y,1)-2*x@y.T
                    err=max(err,float(np.max(abs(dd-d*d))))
                    assert np.array_equal(d>d.diagonal()[:,None],dd>dd.diagonal()[:,None])
                    wins=(d>d.diagonal()[:,None]).sum(1)
                    if method!='residual_plus_shared':
                        assert wins.sum()==len(q)*(len(q)-1)//2
                    for i,j in enumerate(q):
                        rows.append(dict(scheme=scheme,arm=arm,method=method,group=label[b],batch=b,marker=MARKS[m],
                            target=TARGET[j],candidates=len(q),shared_train=len(train),target_train=sum(j in u for u in train),
                            wins=int(wins[i]),pairwise=wins[i]/(len(q)-1),top1=int(wins[i]==len(q)-1),
                            mse=d[i,i]**2/y.shape[1],nearest=TARGET[q[int(d[i].argmin())]]))
            for method,vs in groups([r for r in rows if r['scheme']==scheme and r['arm']==arm],'method').items():
                assert len(vs)==303
                scores=[average([r for r in vs if r['group']!=g],'pairwise') for g in groups(vs,'group')]
                sums.append(dict(scheme=scheme,arm=arm,method=method,n=len(vs),groups=len(scores),
                  n_target_support=sum(r['target_train']>=2 for r in vs),mse=average(vs,'mse'),pairwise=average(vs,'pairwise'),
                  top1=average(vs,'top1'),hits=sum(r['top1'] for r in vs),delete_min=min(scores),delete_max=max(scores)))
    assert err<1e-8 and len(rows)==3636
    dump(out/'target.csv',rows);dump(out/'summary.csv',sums)
    report=dict(rows=len(rows),max_squared_distance_gap=err,seconds=time.monotonic()-start)
    (out/'audit.json').write_text(json.dumps(report,indent=2))
    print(report)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))

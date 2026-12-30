"""Sensitivity analyses of test support, zero queries and h-relative distances."""
from pathlib import Path
import os,itertools,math,json,hashlib,sys
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[var]='1'
import pandas as pd,numpy as np
P=Path(__file__).resolve().parent
D=P/'matched'
C=P/sys.argv[1]
out=P/sys.argv[2]
assert json.loads((C/'audit.json').read_text())['norm_error']<1.e-10
for k,v in json.loads((P/'sensitivity_lock.json').read_text())['files'].items():
    src=P/'expected'/k if (P/'expected'/k).is_file() else P/k
    assert hashlib.sha256(src.read_bytes()).hexdigest()==v
g=pd.read_csv(D/'coverage.csv',dtype={'pool':str})
panel=(D/'panel.txt').read_text().splitlines()
sup=pd.read_csv(D/'template_support.csv')[panel].to_numpy()
n,K=sup.shape
d=np.fromfile(C/'control.bin',dtype='<f8').reshape(16,2,3,K,n).transpose(0,1,2,4,3)
orig=np.fromfile(D/'distance.bin',dtype='<f8').reshape(16,2,-1)[:,1,:3*K*n].reshape(16,3,K,n).transpose(0,1,3,2)
# sensitivity.R skips classes with no cross-batch training pool. Those
# entries are empty placeholders, outside the supported annotation analysis.
sel=((g.level=='class')&(g.shared_n>0)).to_numpy()
gap=np.max(np.abs(d[:,:,0][:,:,sel]-orig[:,1:][:,:,sel]))
assert gap<1.e-12
s=pd.read_csv(P/'results/summary.csv').query("subset=='supported' and reference=='NTC_depth' and level=='class'").set_index(['held_batch','method'])
records=[];tests=[];targets=[];blocks=[];perpools=[]
for bt in [2,1]:
    allowed=(g.level=='class')&(g.batch==bt)
    idx=np.flatnonzero(allowed&(g.target_n>=2)&((sup>=2).sum(1)>=2))
    v=g.iloc[idx].reset_index(drop=True);num=len(v)
    mask=sup[idx]>=2
    labels=np.array([panel.index(t) for t in v.target])
    k=mask.sum(1)
    assert np.all(mask[np.arange(num),labels])
    def weights(m):
        a=v[m]
        x=1/(a.pool.nunique()*a.groupby('pool').cl.transform('nunique')*a.groupby(['pool','cl']).id.transform('size'))
        w=np.zeros(num)
        w[np.flatnonzero(m)]=x.to_numpy()
        assert abs(w.sum()-1)<1e-12
        return w
    w=weights(np.ones(num,dtype=bool))
    b={}
    for j,name in enumerate(panel):
        c=sorted(set(g[allowed].cl))
        key=tuple(int(sup[g[allowed & (g.cl==cl)].index[0],j]) for cl in c)
        if max(key)>=2:b.setdefault(key,[]).append(j)
    for key,m in b.items():
        blocks.append(dict(held_batch=bt,classes='|'.join(c),support='|'.join(map(str,key)),n=len(m),labels='|'.join(panel[j] for j in m)))
    reps=math.prod(math.factorial(len(m)) for m in b.values())
    assert reps<=100000
    perms=np.tile(np.arange(K),(reps,1))
    for r,comb in enumerate(itertools.product(*[list(itertools.permutations(x)) for x in b.values()])):
        for j,values in zip(b.values(),comb):perms[r,j]=values
    assert np.array_equal(perms[0],np.arange(K)) and np.all(mask[np.arange(num)[None,:],perms[:,labels]])
    varied=len(np.unique(labels[np.any(perms[:,labels]!=labels,axis=0)]))
    for mi,method in enumerate(['same_target','shared_residual']):
        for ci,contrast in enumerate(['measured','zero_query','centred_cosine']):
            dist=d[:,mi,ci][:,idx,:]
            pw=np.zeros_like(dist)
            for j in range(K):
                z=dist-dist[:,:,j,None]
                a=np.sum((z>1.e-12)&mask[None,:,:],axis=2)
                ties=np.sum((abs(z)<=1.e-12)&mask[None,:,:],axis=2)
                pw[:,:,j]=np.where(mask[None,:,j],(a+.5*(ties-1))/(k-1),0)
            hit=(dist<=np.where(mask[None,:,:],dist,np.inf).min(axis=2,keepdims=True)+1.e-12)&mask[None,:,:]
            top=hit/hit.sum(axis=2,keepdims=True)
            assert np.max(np.abs(pw.sum(axis=2)/k-.5))<1.e-10
            stats={'pairwise':pw,'top1':top}
            y={name:x.mean(axis=0)[np.arange(num),labels] for name,x in stats.items()}
            fixed=dict(held_batch=bt,method=method,query=contrast)
            for group,m in [('all',np.ones(num,dtype=bool)),('omit_two',~v.target.isin(['KMT2C','LEO1']))]:
                u=weights(m)
                records.append(dict(**fixed,selection=group,queries=m.sum(),pools=v[m].pool.nunique(),labels=v[m].target.nunique(),
                  pairwise=u@y['pairwise'],top1=u@y['top1'],top1_chance=u@(1/k)))
            for tg in sorted(set(v.target)):
                f=v.target==tg
                remain=weights(~f)
                targets.append(dict(**fixed,target=tg,n=f.sum(),training_pools_min=v[f].target_n.min(),training_pools_max=v[f].target_n.max(),
                    weight=w[f].sum(),pairwise_contribution=w[f]@y['pairwise'][f],top1_contribution=w[f]@y['top1'][f],
                    pairwise_omission=remain@y['pairwise'],top1_omission=remain@y['top1']))
            for pool in sorted(set(v.pool)):
                t=weights(v.pool==pool)
                perpools.append(dict(**fixed,pool=pool,pairwise=t@y['pairwise'],top1=t@y['top1'],chance_top1=t@(1/k)))
            if ci:continue
            for metric,statsmat in stats.items():
                mat=statsmat.mean(axis=0)
                per=mat[np.arange(num)[None,:],perms[:,labels]]@w
                assert abs(per[0]-s.loc[(bt,method),metric])<1.e-10
                tests.append(dict(held_batch=bt,method=method,metric=metric,assignments=reps,variable_true_labels=varied,
                                  observed=per[0],null_mean=per.mean(),upper_count=(per>=per[0]-1.e-12).sum(),p_exact=(per>=per[0]-1.e-12).mean()))
out.mkdir(exist_ok=False)
p=np.array([r['p_exact'] for r in tests])
order=np.argsort(p);adj=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(8,0,-1)))
for i,j in enumerate(order):tests[j]['p_holm']=adj[i]
for f,t in [('readout',records),('permutations',tests),('contributions',targets),('blocks',blocks),('pools',perpools)]:
    pd.DataFrame(t).to_csv(out/(f+'.csv'),index=False)
(out/'audit.json').write_text(json.dumps(dict(original_cost_max_gap=gap,protocol_sha256=hashlib.sha256((P/'sensitivity.md').read_bytes()).hexdigest(),
    checksums={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.glob('*.csv')}),indent=2))
print(pd.DataFrame(records).query("method=='same_target'").to_string(index=False))
print(pd.DataFrame(tests).to_string(index=False))

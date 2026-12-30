"""Post hoc CHOOSE query-to-template identification from the local replay."""
import os
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import numpy as np, pandas as pd, json, hashlib,sys,datetime
P=Path(__file__).resolve().parent
D=P/sys.argv[1]
OUT=P/sys.argv[2]
OUT.mkdir(exist_ok=False)
def read(p):return json.loads(p.read_text('utf8'))
def digest(f):
    with f.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
for f,h in read(P/'lock.json')['files'].items():assert digest(P.parent/f)==h
audit=read(D/'audit.json')
assert audit['draws']==16 and audit['queries']==857 and audit['labels']==36 and audit['max_direct_gap']<1e-10
g=pd.read_csv(D/'coverage.csv',dtype={'pool':str})
panel=(D/'panel.txt').read_text().splitlines()
counts=pd.read_csv(D/'template_support.csv')[panel].to_numpy()
lab=np.array([panel.index(t) for t in g.target],dtype=int)
n,K=counts.shape
assert np.array_equal(counts[np.arange(n),lab],g.target_n)
data=np.fromfile(D/'distance.bin',dtype='<f8').reshape(16,2,-1)
dist=data[:,:,:3*K*n].reshape(16,2,3,K,n).transpose(0,1,2,4,3)
zero=data[:,:,3*K*n:]
assert np.isfinite(dist).all() and np.min(dist)>-1.e-12
assert np.max(np.ptp(dist[:,:,0],axis=-1))<1.e-12
arms=['Other_depth','NTC_depth']
methods=['shared','same_target','shared_residual']
old=pd.read_csv(P.parent/'addon/extended_verified/target_replay/target_draws.csv',dtype={'pool':str})
gap=0
for j,arm in enumerate(arms):
    for k,me in enumerate(methods):
        s=old[(old.arm==arm)&(old.method==me)]
        assert np.array_equal(s.target.values.reshape(16,n),np.tile(g.target,(16,1)))
        assert np.array_equal(s.pool.values.reshape(16,n),np.tile(g.pool,(16,1)))
        val=np.take_along_axis(dist[:,j,k],lab[None,:,None],axis=-1)[...,0]
        gap=max(gap,np.max(np.abs(s.model.values.reshape(16,n)-val)),np.max(np.abs(s.zero.values.reshape(16,n)-zero[:,j])))
assert gap<1e-10
B=19999
seed=20261230
eps=1.e-12
summary=[]; perpool=[]; perquery=[]; tests=[]; testdetails=[]; groups=[]; drawstats=[]
for bt in [2,1]:
    for level in ['class','pooled']:
        ix=np.flatnonzero((g.batch==bt)&(g.level==level))
        observed=sorted(set(g.cl.iloc[ix]))
        info=[]
        for c in observed:
            qq=ix[g.cl.iloc[ix].values==c]
            assert np.all(counts[qq]==counts[qq[0]])
            info.append(counts[qq[0]]>=2)
        code=np.array(info,dtype=int).T
        blocks={}
        for jj,profile in enumerate(code):
            name=''.join(str(x) for x in profile)
            blocks.setdefault(name,[]).append(jj)
            groups.append(dict(held_batch=bt,level=level,classes='|'.join(observed),eligibility=name,target=panel[jj]))
        rng=np.random.default_rng(seed)
        perm=np.tile(np.arange(K),(B,1))
        for profile,jj in sorted(blocks.items()):
            if len(jj)>1:perm[:,jj]=np.asarray(jj)[np.argsort(rng.random((B,len(jj))),axis=1)]
        for sub in ['supported','full_36']:
            use=ix[(g.target_n.iloc[ix].values>=2)&((counts[ix]>=2).sum(1)>=2)] if sub=='supported' else ix
            meta=g.iloc[use].reset_index(drop=True)
            support=(counts[use]>=2) if sub=='supported' else np.ones((len(use),K),bool)
            size=support.sum(1)
            truth=lab[use];N=len(use)
            assert np.all(size>=2) and np.all(support[np.arange(N),truth])
            assert np.all(support[np.arange(N)[None,:],perm[:,truth]])
            pc=meta.groupby('pool').cl.transform('nunique').to_numpy()
            cq=meta.groupby(['pool','cl']).target.transform('size').to_numpy()
            wp=1/pc/cq
            npool=meta.pool.nunique()
            wt=wp/npool
            assert abs(wt.sum()-1)<1.e-10
            for ai,arm in enumerate(arms):
                for mi,method in enumerate(methods):
                    d=dist[:,ai,mi][:,use,:]
                    obs=d[:,np.arange(N),truth]
                    # D[draw,query,j] is the cost of predicting the observed query with template j.
                    # Each supported candidate in turn is treated as the putative answer.
                    pw=np.zeros_like(d)
                    for jj in range(K):
                        delta=d-d[:,:,jj,None]
                        better=((delta>eps)&support[None,:,:]).sum(2)
                        ties=((np.abs(delta)<=eps)&support[None,:,:]).sum(2)
                        pw[:,:,jj]=np.where(support[None,:,jj],(better+.5*(ties-1))/(size-1),0)
                    floor=np.where(support[None,:,:],d,np.inf).min(2)
                    top=(d<=floor[:,:,None]+eps)&support[None,:,:]
                    ties=top.sum(2)
                    one=top/ties[:,:,None]
                    exact=top&(ties[:,:,None]==1)
                    assert np.allclose(pw.sum(2)/size,.5) and np.allclose(one.sum(2),1)
                    actpw=pw[:,np.arange(N),truth]; actone=one[:,np.arange(N),truth]
                    strict=exact[:,np.arange(N),truth]
                    if mi==0:
                        assert np.allclose(actpw,.5) and np.allclose(actone,1/size) and not np.any(strict)
                    if sub=='supported' and level=='class' and arm=='NTC_depth' and mi!=0:
                        for metric,y in [('pairwise',pw),('top1',one)]:
                            means=y.mean(0)
                            observed_score=wt@means[np.arange(N),truth]
                            randomized=np.zeros(B)
                            for t in np.unique(truth):
                                scores=wt[truth==t]@means[truth==t]
                                randomized+=scores[perm[:,t]]
                            tail=np.count_nonzero(randomized>=observed_score-1.e-12)
                            tests.append(dict(held_batch=bt,method=method,metric=metric,observed=observed_score,
                                randomization_mean=randomized.mean(),null025=np.quantile(randomized,.025),
                                null975=np.quantile(randomized,.975),exceedances=tail,p=(tail+1)/(B+1),permutations=B,seed=seed))
                            testdetails.append(randomized)
                    fixed=dict(held_batch=bt,level=level,reference=arm,subset=sub,method=method)
                    vals=dict(model_mse=obs,zero_mse=zero[:,ai,use],pairwise=actpw,top1=actone,unique_top1=strict,
                              chance_top1=np.broadcast_to(1/size,(16,N)),any_top_tie=ties>1)
                    calc={k:v.mean(0) for k,v in vals.items()}
                    for ii,row in meta.iterrows():
                        perquery.append(dict(**fixed,pool=row.pool,celltype=row.cl,target=row.target,candidates=size[ii],
                               cells=row.pairs,template_pools=row.target_n,**{k:v[ii] for k,v in calc.items()}))
                    for drawno in range(16):
                        drawstats.append(dict(**fixed,draw=drawno+1,**{k:wt@v[drawno] for k,v in vals.items()}))
                    for pool in sorted(set(meta.pool)):
                        keep=meta.pool.values==pool
                        perpool.append(dict(**fixed,pool=pool,queries=keep.sum(),**{k:wp[keep]@v[keep] for k,v in calc.items()}))
                    summary.append(dict(**fixed,source_queries=len(ix),queries=N,targets=meta.target.nunique(),pools=npool,
                        strata=meta.id.nunique(),min_candidates=size.min(),max_candidates=size.max(),
                        direct_unavailable=(meta.target_n<2).sum(),**{k:wt@v for k,v in calc.items()}))
pvals=np.array([t['p'] for t in tests])
assert len(pvals)==8
order=np.argsort(pvals)
adj=np.minimum(1,np.maximum.accumulate(pvals[order]*np.arange(len(order),0,-1)))
for rank,index in enumerate(order):tests[index]['p_holm']=adj[rank]
pd.DataFrame(tests).to_csv(OUT/'randomization.csv',index=False)
np.savez_compressed(OUT/'null_draws.npz',values=np.stack(testdetails))
pd.DataFrame(groups).to_csv(OUT/'label_blocks.csv',index=False)
s=pd.DataFrame(summary);p=pd.DataFrame(perpool);draw=pd.DataFrame(drawstats);q=pd.DataFrame(perquery)
keys=list(fixed)
for key,rows in p.groupby(keys):
    same=(s[keys].values==np.array(key,dtype=object)).all(axis=1)
    assert same.sum()==1
    for name in ['pairwise','top1','model_mse','zero_mse']:
        assert abs(s.loc[same,name].iloc[0]-rows[name].mean())<1.e-10
        drop=(rows[name].sum()-rows[name])/(len(rows)-1)
        s.loc[same,name+'_drop_min']=drop.min();s.loc[same,name+'_drop_max']=drop.max()
for key,rows in draw.groupby(keys):
    same=(s[keys].values==np.array(key,dtype=object)).all(axis=1)
    for name in ['pairwise','top1']:
        assert abs(s.loc[same,name].iloc[0]-rows[name].mean())<1.e-10
        s.loc[same,name+'_draw_min']=rows[name].min();s.loc[same,name+'_draw_max']=rows[name].max()
idx=keys[:-1]
for method in ['shared','same_target']:
    m=s[s.method==method][idx+['model_mse']].rename(columns={'model_mse':method+'_mse'})
    s=s.merge(m,on=idx,how='left',validate='many_to_one')
s['shared_vs_same_pct']=100*(1-s.shared_mse/s.same_target_mse)
s['gain_vs_zero_pct']=100*(1-s.model_mse/s.zero_mse)
for label,data in [('summary',s),('pools',p),('query',q),('draws',draw)]:data.to_csv(OUT/(label+'.csv'),index=False)
rec=dict(checked=datetime.datetime.now().astimezone().isoformat(),raw_replay=audit,diagonal_max_gap=gap,
         original_rows=len(old),query_summaries=len(q),dissimilarity_sha256=digest(D/'distance.bin'),
         files={f.name:digest(f) for f in sorted(OUT.glob('*'))},score_script_sha256=digest(Path(__file__)))
(OUT/'audit.json').write_text(json.dumps(rec,indent=2))
print(s.query("reference=='NTC_depth' and level=='class'")[['held_batch','method','subset','queries','targets','pools','min_candidates','max_candidates','pairwise','top1','chance_top1','shared_vs_same_pct']].round(5).to_string(index=False))
print(pd.DataFrame(tests).round(5).to_string(index=False))

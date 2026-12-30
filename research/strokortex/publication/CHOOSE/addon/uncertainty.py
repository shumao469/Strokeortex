"""Conditional reference and cluster composition diagnostics. No population confidence statements."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import numpy as np, pandas as pd, json,sys,time,hashlib
P=Path(__file__).resolve().parent
B=P.parent
def gain(x):
    assert (x[...,0]>0).all() and (x[...,2]>0).all()
    a=100*(1-x[...,1]/x[...,0]);b=100*(1-x[...,3]/x[...,2])
    return np.stack((a,b,b-a),axis=-1)
def summarize(data,label,arm0,arm1,cluster='cluster',draw='draw'):
    assert not data.duplicated([cluster,draw,'arm']).any()
    f=data.pivot(index=[cluster,draw],columns='arm',values=['zero','model'])
    assert not f.isna().any().any()
    units=list(f.index.unique(0));nd=len(f.index.unique(1))
    a=f.loc[:,[(q,m) for m in (arm0,arm1) for q in ('zero','model')]].values.reshape(len(units),nd,4)
    assert np.isfinite(a).all()
    ag=a.mean(1);point=gain(ag.mean(0))
    per=[]
    for i,g in enumerate(units):
        y=gain(ag[i]);d=gain(a[i])[:,2];om=gain(np.delete(ag,i,axis=0).mean(0))[2] if len(ag)>1 else None
        per.append(dict(source=label,unit=g,arm0=arm0,arm1=arm1,zero0=ag[i,0],model0=ag[i,1],zero1=ag[i,2],model1=ag[i,3],
                  gain0=y[0],gain1=y[1],difference_pp=y[2],draws=nd,draw_min=d.min() if nd>1 else None,draw_max=d.max() if nd>1 else None,
                  negative_draws=int(sum(d<0)) if nd>1 else None,omit_unit_delta_pp=om))
    r=dict(source=label,arm0=arm0,arm1=arm1,units=len(units),gain0=point[0],gain1=point[1],difference_pp=point[2],
           units_negative=int(sum(gain(ag)[:,2]<0)))
    if len(ag)>1:
        delete=np.array([u['omit_unit_delta_pp'] for u in per])
        r.update(omit_min=delete.min(),omit_max=delete.max())
    if len(ag)>=3:
        w=np.random.default_rng(20261229).exponential(size=(20000,len(units)))
        w/=w.sum(axis=1,keepdims=True)
        res=gain(w@ag)
        for j,name in enumerate(['gain0','gain1','delta']):
            lo,hi=np.quantile(res[:,j],[.025,.975])
            r[name+'_w025']=lo;r[name+'_w975']=hi
    if nd>1:
        dd=gain(a.mean(0))[:,2]
        r.update(draw_min=dd.min(),draw_max=dd.max(),negative_draws=int(sum(dd<0)))
    return r,per
def add(d,name,a,b):
    r,p=summarize(d,name,a,b)
    all_results.append(r);all_groups.extend(p)
    return r
def cortex():
    d=pd.read_csv(B/'cortex/run/controlled_by_marker_draw.csv')
    orig=pd.read_csv(B/'cortex/run/controlled_summary.csv')
    mapping=json.loads((B/'cortex/sources.json').read_text())
    for sch in ['batch','prefix']:
        sub=d.query("scheme==@sch and training==evaluation and training in ['random','joint']").copy()
        v=sub.groupby(['batch','training','draw'],as_index=False)[['zero','model']].mean()
        v['cluster']=v.batch if sch=='batch' else v.batch.map({b:t['prefix'] for b,t in mapping.items()})
        g=v.groupby(['cluster','training','draw'],as_index=False)[['zero','model']].mean().rename(columns={'training':'arm'})
        z=add(g,'cortex_'+sch,'random','joint')
        for j,arm in enumerate(['random','joint']):
            truth=orig.query('scheme==@sch and training==@arm and evaluation==@arm').gain_pct.item()
            assert abs(z['gain'+str(j)]-truth)<1e-8
        if sch=='batch':
            for missing in set(mapping)-set(v.batch):all_groups.append(dict(source='cortex_batch',unit=missing,arm0='random',arm1='joint',reason='No eligible marker block'))
def mouse():
    for age in ('p14','p4','e14'):
        p=B/'mouse'/age
        v=pd.read_csv(p/'by_library.csv').query("population=='ALL' and split=='library_target' and method=='shared' and reference in ['A','C']").copy()
        v['draw']=0
        z=add(v.rename(columns={'reference':'arm','library':'cluster'}),age,'A','C')
        y=pd.read_csv(p/'changes.csv').query("population=='ALL' and split=='library_target' and method=='shared' and omit=='ALL'").C_minus_A_pp.item()
        assert abs(y-z['difference_pp'])<1e-9
def choose(p,label):
    v=pd.read_csv(p/'per_draw.csv',dtype={'pool':str,'batch':str})
    eligible=pd.read_csv(p/'groups.csv',dtype={'pool':str,'batch':str})
    table=pd.read_csv(p/'summary.csv')
    for level in ['class','pooled']:
        for by in ['pool','batch']:
            q=v.query("level==@level and by==@by and train==evaluate and train in ['NTC_depth','Other_depth']").copy()
            if not len(q):continue
            assert all(q.zero_fallback==(q.n_train<2))
            for supp in (False,True):
                use=q.query("n_train>=2") if supp else q
                for bt,h in [('ALL',use)]+list(use.groupby('batch')):
                    if (bt!='ALL' and by=='pool') or (bt=='ALL' and by=='batch'):continue
                    st=label+'_'+level+'_'+by+('' if bt=='ALL' else '_'+bt)+('_supported' if supp else '')
                    ids=h.drop_duplicates(['pool','cl'])
                    avail=ids.n_train.ge(2).sum()
                    coverage.append(dict(source=st,represented_pools=h.pool.nunique(),classes_or_pools=len(ids),trained_strata=avail,
                        available_batches=eligible.query('level==@level').batch.nunique(),retained_targets_sum=eligible.query('level==@level').merge(ids[['pool','cl']],on=['pool','cl']).targets.sum(),
                        status='estimable' if avail else 'all_fallback_no_estimate'))
                    if not avail:continue
                    g=h.groupby(['pool','train','repno'],as_index=False)[['model_mse','zero_mse']].mean()
                    g=g.rename(columns={'pool':'cluster','train':'arm','repno':'draw','zero_mse':'zero','model_mse':'model'})
                    z=add(g,st,'Other_depth','NTC_depth')
                    if not supp and by=='pool':
                        for j,a in enumerate(['Other_depth','NTC_depth']):
                            gold=table.query('by==@by and level==@level and train==@a and evaluate==@a').gain_pct.item()
                            assert abs(gold-z['gain'+str(j)])<1e-7
    for level in ['class','pooled']:
        for by in ['pool','batch']:
            q=v.query("level==@level and by==@by and train==evaluate and train in ['NTC_depth','Other_depth']").copy()
            if by=='batch' and q.batch.nunique()<2:continue
            for train in ['Other_depth','NTC_depth']:
                pair=v.query('level==@level and by==@by and train==@train and evaluate in ["NTC_depth","Other_depth"]')
                if not len(pair) or not (pair.n_train>=2).any():continue
                g=pair.groupby(['pool','batch','evaluate','repno'],as_index=False)[['model_mse','zero_mse']].mean()
                if by=='batch':g=g.groupby(['batch','evaluate','repno'],as_index=False)[['model_mse','zero_mse']].mean()
                g=g.rename(columns={by:'cluster','evaluate':'arm','repno':'draw','zero_mse':'zero','model_mse':'model'})
                add(g,label+'_'+level+'_'+by+'_fixed_'+train,'Other_depth','NTC_depth')
def ge_targets(p,out):
    audit=json.loads((p/'verified.json').read_text())
    v=pd.read_csv(p/'target_draws.csv',dtype={'pool':str})
    assert len(v)==audit['rows']
    count=v.drop_duplicates(['pool','cl','target','level'])
    count.to_csv(out/'target_support.csv',index=False)
    summary=[]
    for level in ['class','pooled']:
        for meth in ['shared','same_target','shared_residual']:
            for sel in [False,True]:
                t=v.query("level==@level and method==@meth")
                if sel:t=t.query("target_n>=2")
                g=t.groupby(['pool','arm','repno','cl'],as_index=False)[['zero','model','pairwise','top1']].mean().groupby(['pool','arm','repno'],as_index=False)[['zero','model','pairwise','top1']].mean()
                z=add(g.rename(columns={'pool':'cluster','repno':'draw'}),'target_'+level+'_'+meth+('_supported' if sel else ''),'Other_depth','NTC_depth')
                for j,a in enumerate(['Other_depth','NTC_depth']):
                    v0=t[t.arm==a].drop_duplicates(['pool','cl','target'])
                    r=g[g.arm==a]
                    summary.append(dict(level=level,method=meth,subset='supported' if sel else 'all',arm=a,units=len(v0),targets=v0.target.nunique(),
                         pools=v0.pool.nunique(),two_training_pools=(v0.target_n>=2).sum(),model=r.model.mean(),zero=r.zero.mean(),gain_pct=z['gain'+str(j)],
                         pairwise=r.pairwise.mean(),strict_top1=r.top1.mean()))
    pd.DataFrame(summary).to_csv(out/'target_summary.csv',index=False)
def main():
    out=P/sys.argv[2];out.mkdir(exist_ok=True)
    if sys.argv[1]=='base':
        cortex();mouse();choose(B/'choose/analysis/complete','GE')
        ge_targets(P/json.loads((P/'ge_status.json').read_text())['out'],out)
    elif sys.argv[1]=='extension':choose(P/'choose_extension/complete','CHOOSE_full')
    else:raise ValueError('base or extension')
    for f,data in [('overview',all_results),('unit_ranges',all_groups),('coverage',coverage)]:
        pd.DataFrame(data).to_csv(out/(f+'.csv'),index=False)
    (out/'receipt.json').write_text(json.dumps(dict(source=sys.argv[1],summaries=len(all_results),groups=len(all_groups),
        files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.glob('*.csv')},weights=20000,seed=20261229),indent=2))
    print(len(all_results),len(all_groups))
all_results=[];all_groups=[];coverage=[]
if __name__=='__main__':main()

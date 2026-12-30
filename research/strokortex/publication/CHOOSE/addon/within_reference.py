"""Post hoc fixed-reference comparison. Reuse all frozen target predictions, no retraining."""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
import sys,pandas as pd,numpy as np,hashlib,json
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P))
import uncertainty as u
def sha(f):
    with f.open('rb') as s:return hashlib.file_digest(s,'sha256').hexdigest()
main=P/'extended_verified'
if not main.is_dir():main=P/'extended_pending'
raw=main/'target_replay/target_draws.csv'
audit=json.loads((main/'analysis_receipt.json').read_text())
assert not audit['synthetic'] and audit['matched_loss_error']<1.e-10
assert all(sha(main/k)==h for k,h in audit['files'].items())
d=pd.read_csv(raw,dtype={'pool':str,'batch':str})
summary=pd.read_csv(main/'targets_by_batch.csv',dtype={'held_batch':str})
assert len(d)==audit['rows'] and not d.duplicated(['level','cl','batch','pool','arm','target','method','repno']).any()
assert d.groupby(['level','cl','batch','pool','arm','target','repno']).zero.nunique().eq(1).all()
res=[];units=[]
for (bt,lv,arm),frame in d.groupby(['batch','level','arm']):
    for sel in ('all','same_target_supported'):
        a=frame if sel=='all' else frame[frame.target_n>=2]
        k=summary.query('held_batch==@bt and level==@lv and subset==@sel and arm==@arm').set_index('method')
        y=a.groupby(['pool','cl','repno','method'])[['zero','model','pairwise','top1']].mean().groupby(['pool','repno','method']).mean()
        values=y.groupby('method').mean()
        assert np.max(np.abs(values-k.loc[values.index,values.columns]).values)<1e-10
        methods=['shared','same_target','shared_residual']
        for model,ref in [('shared','same_target'),('shared','shared_residual'),('shared_residual','same_target')]:
            v=y.xs(model,level='method');w=y.xs(ref,level='method')
            m=pd.DataFrame(dict(model=v.model,zero=w.model,arm='relative')).reset_index()
            first=m.copy()
            first['arm']='identity'
            first['model']=first.zero
            title='/'.join((bt,lv,arm,sel,model,ref))
            s,parts=u.summarize(pd.concat([first,m],ignore_index=True),title,'identity','relative','pool','repno')
            assert abs(s['gain1']-100*(1-k.loc[model,'model']/k.loc[ref,'model']))<1.e-9
            out=dict(held_batch=bt,stratum=lv,scoring=arm,subset=sel,model=model,comparison=ref,pools=s['units'],
                     measured_units=k.loc[model,'units'],target_labels=k.loc[model,'target_labels'],
                     model_mse=k.loc[model,'model'],comparator_mse=k.loc[ref,'model'],gain_pct=s['gain1'],
                     paired_low=s.get('delta_w025'),paired_high=s.get('delta_w975'),
                     drop_min=s.get('omit_min'),drop_max=s.get('omit_max'),draw_min=s['draw_min'],draw_max=s['draw_max'],
                     pairwise_gap_pp=100*(v.pairwise-w.pairwise).mean(),top1_gap_pp=100*(v.top1-w.top1).mean())
            res.append(out)
            for r in parts:units.append(dict(held_batch=bt,stratum=lv,scoring=arm,subset=sel,model=model,comparison=ref,pool=r['unit'],model_mse=r['model1'],comparator_mse=r['zero1'],gain_pct=r['gain1'],drop_this_pool=r['omit_unit_delta_pp'],draw_min=r['draw_min'],draw_max=r['draw_max']))
out=P/'provisional_factors'
for f,rows in [('paired_models.csv',res),('models_by_pool.csv',units)]:
    t=pd.DataFrame(rows)
    if (out/f).exists():assert (out/f).read_text('utf8').splitlines()==t.to_csv(index=False).splitlines()
    else:t.to_csv(out/f,index=False,mode='x')
print(pd.DataFrame(res).query("stratum=='class' and scoring=='NTC_depth' and model=='shared' and comparison=='same_target'").iloc[:,[0,3,11,12,13,14,15,16,17,18,19]].round(3).to_string(index=False))
print(pd.DataFrame(units).query("stratum=='class' and scoring=='NTC_depth' and model=='shared' and comparison=='same_target' and held_batch=='2' and subset=='all'")[['pool','gain_pct','draw_min','draw_max']].round(2).to_string(index=False))
print(sha(raw))

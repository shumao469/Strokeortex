"""Fit folds, audit the historical endpoints, and estimate controlled contrasts."""
from pathlib import Path
import os, sys, csv, time, argparse, itertools
from collections import defaultdict, Counter
from statistics import fmean
sys.path.insert(0,str(Path(__file__).resolve().parent))
from prepare import (P, ARMS, MARKS, TARGET, FILES, DRAWS, N, read, save, tab, hashfile, now, np, psutil)
import forecast

B=list(FILES)
LABELS={'batch':{b:b for b in B},'prefix':{b:f['prefix'] for b,f in FILES.items()}}
Z=np.zeros(N-31)
def write(p,rows):
    with p.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def index(rows,key):
    d=defaultdict(list)
    for r in rows:d[r[key]].append(r)
    return d
def avg(rows,metrics):
    by_batch={}
    for b,sub in index(rows,'batch').items():
        groups=index(sub,'marker') if 'marker' in sub[0] else {'all':sub}
        by_batch[b]={k:fmean(fmean(r[k] for r in v) for v in groups.values()) for k in metrics}
    labels=LABELS[rows[0]['scheme']]
    groups=set(labels[b] for b in by_batch)
    result={k:fmean(fmean(z[k] for b,z in by_batch.items() if labels[b]==g) for g in sorted(groups)) for k in metrics}
    return result,by_batch

def verify(rows,name,keys):
    gold=tab(P/('expected_'+name+'.tsv'))
    ix={tuple(r[k] for k in keys):r for r in rows}
    assert len(rows)==len(ix)==len(gold)
    cols=[k for k in gold[0] if k not in keys]
    worst=0.
    for r in gold:
        actual=ix.pop(tuple(r[k] for k in keys))
        worst=max(worst,max(abs(actual[k]-float(r[k])) for k in cols))
    assert not ix and worst<1e-12,(name,worst)
    return dict(rows=len(rows),comparisons=len(rows)*len(cols),max_abs=float(worst))

def folds(scheme):
    labels=LABELS[scheme]
    for group in dict.fromkeys(labels.values()):
        tr=[b for b in B if labels[b]!=group];held=[b for b in B if labels[b]==group]
        assert not set(tr)&set(held)
        yield tr,held

def gain(a,b):return float((1-a/b)*100)
def original(data,out):
    rows=[];summaries=[]
    diff=np.stack([data[b]['diff'] for b in B]);ok=np.stack([data[b]['ok'] for b in B])
    own=data[B[0]]['own']
    assert all(np.array_equal(own,data[b]['own']) for b in B)
    columns=['zero','direct','common','mismatch','calibrated']+[f'shift{k:02d}' for k in range(1,12)]
    for a,definition in enumerate(['relative','single']):
        for scheme,labels in LABELS.items():
            item=[]
            for tr,held in folds(scheme):
                it=[B.index(t) for t in tr]
                p,scale,_,support=forecast.predict(diff[it,a],ok[it,a],np.array([labels[t] for t in tr]),own)
                for b in held:
                    i=B.index(b)
                    for j in np.flatnonzero(ok[i,a]):
                        truth=diff[i,a,j]
                        template=p[1,(np.arange(1,12)+j)%12].copy()
                        template[:,own[j]]=0
                        pred=np.vstack((p[:,j],template))
                        mse=((pred-truth)**2).sum(1)/(N-1)
                        assert abs(mse[3]-mse[5])<1e-13
                        item.append(dict(definition=definition,scheme=scheme,batch=b,target=TARGET[j],
                                         n_train=int(support[j]),scale=scale,**dict(zip(columns,mse.tolist()))))
            rows.extend(item)
            res,_=avg(item,columns)
            summaries.append(dict(definition=definition,scheme=scheme,n=len(item),**res,
                                  gain_pct=gain(res['common'],res['zero']),vs_direct_pct=gain(res['common'],res['direct']) if res['direct'] else None))
    write(out/'full_units.csv',rows);write(out/'full_summary.csv',summaries)
    return verify(rows,'definition',['definition','scheme','batch','target'])

def fit(donors,labels,residual):
    if len(donors)<2:return Z,Z,False
    template=np.mean(list(donors.values()),axis=0)
    if not residual:return template,template,True
    groups=sorted(set(labels[b] for b in donors))
    if len(groups)<3:return template,Z,False
    valid=[]
    for g in groups:
        inner=[v for b,v in donors.items() if labels[b]!=g]
        assert len(inner)>=2
        y=np.array([v for b,v in donors.items() if labels[b]==g])
        mu=np.mean(inner,axis=0)
        valid.append([np.mean(y**2),np.mean((y-mu)**2)])
    z,h=np.mean(valid,0)
    passed=z>0 and h<=.99*z
    return template,template if passed else Z,passed

def marker_analysis(data,out):
    summaries=[];rows=[];perbatch=[]
    metrics=['common_zero','common','residual_zero','direct','gated']+[f'{arm}_shift{k:02d}' for arm in ['direct','gated'] for k in range(1,12)]
    for a,mode in enumerate(['broad','matched']):
        values={}
        for b in B:
            d=data[b]
            for m,marker in enumerate(MARKS):
                y={int(j):v for (arm,mi,j),v in zip(d['ids'],d['profiles']) if arm==a and mi==m}
                if len(y)<3:continue
                y0=np.mean(list(y.values()),axis=0)
                values[b,m]={-1:y0,**{j:v-y0 for j,v in y.items()}}
                if a==1:
                    k=d['markers'].tolist().index(m)
                    assert np.max(abs(y0-d['controls'][k,-1]))<1e-10
        for scheme,labels in LABELS.items():
            for tr,held in folds(scheme):
                for m,marker in enumerate(MARKS):
                    fitset={j:{b:values[b,m][j] for b in tr if j in values.get((b,m),{})} for j in range(-1,12)}
                    estimates={j:fit(donors,labels,j!=-1) for j,donors in fitset.items()}
                    for b in held:
                        if (b,m) not in values:continue
                        y=values[b,m]
                        pred=estimates[-1][0]
                        common_zero=float(np.mean(y[-1]**2));common=float(np.mean((y[-1]-pred)**2))
                        for j in range(12):
                            if j not in y:continue
                            shifted=[estimates[(j+k)%12][u] for u in [0,1] for k in range(1,12)]
                            scores=[common_zero,common]+[float(np.mean((y[j]-v)**2)) for v in [Z,*estimates[j][:2],*shifted]]
                            rows.append(dict(mode=mode,scheme=scheme,batch=b,marker=marker,target=TARGET[j],
                                        common_used=int(len(fitset[-1])>=2),direct_used=int(len(fitset[j])>=2),
                                        accepted=int(estimates[j][2]),**dict(zip(metrics,scores))))
    write(out/'marker_units.csv',rows)
    audit=verify(rows,'mode',['mode','scheme','batch','marker','target'])
    for scheme in LABELS:
        grouped=index([r for r in rows if r['scheme']==scheme],'mode')
        panels=[]
        for arm in ['broad','matched']:
            panel=defaultdict(set)
            for r in grouped[arm]:panel[r['batch'],r['marker']].add(r['target'])
            panels.append(panel)
        common=set(panels[0])&set(panels[1])
        equal={k for k in common if panels[0][k]==panels[1][k]}
        for arm,group in grouped.items():
            paired=[r for r in group if r['target'] in panels[1][r['batch'],r['marker']]]
            identical=[r for r in group if (r['batch'],r['marker']) in equal]
            assert len(paired)==303 and len(identical)==246
            for subset,units in [('native',group),('common',paired),('same_eval_panel',identical)]:
                res,batch=avg(units,metrics)
                meta=dict(scheme=scheme,mode=arm,subset=subset)
                summaries.append(dict(**meta,n=len(units),batches=len(batch),n_template=sum(r['common_used'] for r in units),
                   n_accepted=sum(r['accepted'] for r in units),gain_pct=gain(res['common'],res['common_zero']),**res))
                for b,z in batch.items():perbatch.append(dict(**meta,batch=b,**z))
    write(out/'marker_summary.csv',summaries);write(out/'marker_by_batch.csv',perbatch)
    return audit

def controlled(data,out):
    unit={};results=[];draws=[];perbatch=[];summaries=[]
    for b,d in data.items():
        for m,v in zip(d['markers'],d['controls']):
            unit[b,int(m)]=v
    assert len(unit)==31
    pairs=list(itertools.product(range(4),repeat=2))+[(i,i) for i in range(4,7)]
    for scheme in LABELS:
        # The deterministic anchors have identical values across draws.
        for tr,held in folds(scheme):
            for b in held:
                for m in range(6):
                    if (b,m) not in unit:continue
                    y=unit[b,m]
                    donors=[unit[t,m] for t in tr if (t,m) in unit]
                    pred=np.mean(donors,axis=0) if len(donors)>=2 else np.zeros_like(y)
                    y2=np.mean(y*y,axis=1)
                    for a,c in pairs:
                        count=DRAWS if a<4 else 1
                        pi=np.arange(count)*4+a if a<4 else [-7+a]
                        yi=np.arange(count)*4+c if c<4 else [-7+c]
                        diff=y[yi]-pred[pi]
                        losses=np.mean(diff**2,axis=1)
                        for k in range(count):
                            results.append(dict(scheme=scheme,training=ARMS[a],evaluation=ARMS[c],batch=b,marker=MARKS[m],draw=k,
                                          n_train=len(donors),zero=float(y2[yi[k]]),model=float(losses[k])))
        for a,c in pairs:
            meta=dict(scheme=scheme,training=ARMS[a],evaluation=ARMS[c])
            subset=[r for r in results if all(r[k]==v for k,v in meta.items())]
            aggs=[]
            for k,group in index(subset,'draw').items():
                val,_=avg(group,['zero','model'])
                aggs.append(gain(val['model'],val['zero']))
                draws.append(dict(**meta,draw=k,**val,gain_pct=aggs[-1]))
            v,by=avg(subset,['zero','model'])
            for b,z in by.items():
                perbatch.append(dict(**meta,batch=b,**z,gain_pct=gain(z['model'],z['zero'])))
            summaries.append(dict(**meta,draws=len(aggs),**v,gain_pct=gain(v['model'],v['zero']),
                 draw_min=min(aggs),draw_max=max(aggs),improved_batches=sum(z['model']<z['zero'] for z in by.values()),batches=len(by)))
    write(out/'controlled_by_marker_draw.csv',results)
    write(out/'controlled_by_draw.csv',draws)
    write(out/'controlled_by_batch.csv',perbatch)
    write(out/'controlled_summary.csv',summaries)
    deltas=[]
    for scheme in LABELS:
        diagonal={r['training']:r for r in summaries if r['scheme']==scheme and r['training']==r['evaluation']}
        r=diagonal['random'];j=diagonal['joint']
        deltas.append(dict(scheme=scheme,gain_difference_pp=j['gain_pct']-r['gain_pct'],
                      zero_change_pct=100*(j['zero']/r['zero']-1),model_change_pct=100*(j['model']/r['model']-1)))
    write(out/'primary_contrasts.csv',deltas)
    return deltas

def main():
    a=argparse.ArgumentParser()
    a.add_argument('--out',required=True,type=Path)
    out=a.parse_args().out
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    else:os.nice(10)
    while True:
        status=read(out/'status.json')
        if status['stage']=='failed':raise RuntimeError(status)
        if status['stage'] in ['aggregate','batch_complete']:
            if not psutil.pid_exists(status['pid']):raise RuntimeError('Aggregation stopped')
            time.sleep(2)
        else:break
    start=time.monotonic()
    def tick(stage,**info):
        s=dict(stage=stage,updated=now(),elapsed_scoring_s=round(time.monotonic()-start,2),pid=os.getpid(),completed=12,total=12,**info)
        save(out/'status.json',s);print(s,flush=True)
    try:
        tick('input_audit')
        freeze=read(out/'freeze.json')
        assert all(hashfile(P/f)==h for f,h in freeze['pins'].items())
        assert len(set(x['axis_sha256_raw'] for x in FILES.values()))==1
        report=dict(score_sha256=hashfile(Path(__file__)),input_freeze_sha256=hashfile(out/'freeze.json'),started=now())
        save(out/'score_receipt.json',report)
        data={};qc=Counter();support=[];checks=0
        for b in B:
            rec=read(out/(b+'.json'));path=out/(b+'.npz')
            assert hashfile(path)==rec['sha256']
            with np.load(path,allow_pickle=False) as z:data[b]=dict(z)
            qc.update({k:v for k,v in rec['qc'].items() if k!='counts'})
            support.extend(rec['support']);checks+=rec['selection_checks']
        assert list(qc[k] for k in ['total','pass_qc','classified','guide_assignments','other_guide'])==[127639,95558,45421,29174,28852]
        assert checks==303*4*DRAWS
        have={(r['batch'],r['marker'],r['target']) for r in support}
        for b,m,t in itertools.product(B,MARKS,TARGET):
            if (b,m,t) not in have:support.append(dict(batch=b,marker=m,target=t,positive=0,reference=0,pairs=0))
        assert len(support)==864
        write(out/'support.csv',support)
        report.update(qc=qc,reference_draw_checks=checks)
        tick('historical_135')
        report['full']=original(data,out)
        tick('historical_marker')
        report['marker']=marker_analysis(data,out)
        tick('controlled_matching')
        report['controlled']=controlled(data,out)
        report.update(finished=now(),elapsed_s=round(time.monotonic()-start,3),prepare_s=sum(read(out/(b+'.json'))['seconds'] for b in B),
                      outputs={f.name:hashfile(f) for f in out.glob('*.csv')})
        save(out/'audit.json',report)
        tick('complete',audit_sha256=hashfile(out/'audit.json'))
    except Exception as e:tick('failed_scoring',error=repr(e));raise
if __name__=='__main__':main()


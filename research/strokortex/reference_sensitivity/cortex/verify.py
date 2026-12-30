"""Recheck controlled errors via Gram products and explicit hierarchical weights."""
import os, sys, csv, argparse, hashlib, json, time
from collections import defaultdict, Counter
from pathlib import Path
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np
if not __debug__: raise RuntimeError("Assertions are required")
def rows(f):
    with f.open(encoding='utf8',newline='') as h:return list(csv.DictReader(h))
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def obj(p):return json.loads(p.read_text(encoding='utf8'))
def weighted(recs,labels):
    groups={labels[r['batch']] for r in recs}
    batches={r['batch'] for r in recs}
    per_group=Counter(labels[b] for b in batches)
    per_batch=Counter(r['batch'] for r in recs)
    w=np.array([1/(len(groups)*per_group[labels[r['batch']]]*per_batch[r['batch']]) for r in recs])
    assert abs(w.sum()-1)<1.e-13
    a,b=w@np.array([[float(r['zero']),float(r['model'])] for r in recs])
    return [a,b,100*(1-b/a)]
def main(out,raw):
    start=time.monotonic()
    source=Path(__file__).resolve().parent
    receipt=obj(out/'audit.json')
    for p,h in receipt['outputs'].items():assert digest(out/p)==h,p
    assert digest(out/'freeze.json')==receipt['input_freeze_sha256']
    panels=obj(source/'sources.json')
    frozen=obj(out/'freeze.json')
    labels={'batch':{b:b for b in panels},'prefix':{b:f['prefix'] for b,f in panels.items()}}
    units=rows(out/'controlled_by_marker_draw.csv')
    summary=rows(out/'controlled_summary.csv')
    assert len(units)==2*31*(4*4*16+3)
    assert len(summary)==38
    scores=defaultdict(list)
    for r in units:scores[r['scheme'],r['training'],r['evaluation']].append(r)
    widest=0.
    for r in summary:
        key=r['scheme'],r['training'],r['evaluation']
        agg=weighted(scores[key],labels[key[0]])
        widest=max(widest,max(abs(a-float(r[v])) for a,v in zip(agg,['zero','model','gain_pct'])))
    assert widest<1e-10
    report=dict(tables=len(receipt['outputs']),checked_entries=len(units),
                summary_max_abs_including_percent=widest)
    if raw:
        errors=[]
        markers='Slc17a7 Gad1 Aqp4 Olig1 Cx3cr1 Cldn5'.split()
        vectors=defaultdict(dict)
        for b in panels:
            path=out/(b+'.npz')
            assert digest(path)==obj(out/(b+'.json'))['sha256']
            with np.load(path,allow_pickle=False) as data:
                for i,v in zip(data['markers'],data['controls']):vectors[markers[int(i)]][b]=v
        for m,values in vectors.items():
            names=list(values)
            x=np.concatenate(list(values.values()),axis=0)
            g=x@x.T/x.shape[1]
            width=values[names[0]].shape[0]
            for r in units:
                if r['marker']!=m: continue
                label=labels[r['scheme']]
                eligible=[i for i,b in enumerate(names) if label[b]!=label[r['batch']]]
                assert len(eligible)==int(r['n_train'])
                def slice_id(arm):
                    i=frozen['arms'].index(arm)
                    return int(r['draw'])*4+i if i<4 else width-7+i
                query=width*names.index(r['batch'])+slice_id(r['evaluation'])
                train=np.array(eligible,dtype=int)*width+slice_id(r['training'])
                zero=g[query,query]
                model=zero
                if len(train)>=2:model+=g[np.ix_(train,train)].mean()-2*g[train,query].mean()
                errors.extend([abs(zero-float(r['zero'])),abs(model-float(r['model']))])
        assert len(errors)==2*len(units) and max(errors)<1e-12
        report.update(gram_checks=len(errors),gram_max_abs=float(max(errors)))
    # Exploratory leave-one-group-out influence on fixed predictions.
    influence=[]
    for scheme,labs in labels.items():
        for omit in sorted(set(labs.values())):
            results=[]
            for arm in ['random','joint']:
                all_rows=scores[scheme,arm,arm]
                sub=[r for r in all_rows if labs[r['batch']]!=omit]
                if len(sub)<len(all_rows): results.append(weighted(sub,labs)[2])
            if results:influence.append(dict(scheme=scheme,omitted=omit,random=results[0],joint=results[1],delta_pp=results[1]-results[0]))
    report['posthoc_fixed_predictions']={}
    for scheme in labels:
        vals=[r['delta_pp'] for r in influence if r['scheme']==scheme]
        report['posthoc_fixed_predictions'][scheme]=[min(vals),max(vals)]
    report['elapsed_s']=round(time.monotonic()-start,2)
    print(json.dumps(report,indent=2))
    if raw:
        (out/'independent_audit.json').write_text(json.dumps(report,indent=2)+'\n','utf8')
        with (out/'posthoc_influence.csv').open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(influence[0]));w.writeheader();w.writerows(influence)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--arrays',action='store_true')
    args=p.parse_args()
    main(args.out,args.arrays)


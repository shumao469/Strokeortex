"""Recompute group-level reference sensitivity from the public GEO bulk count files."""
from pathlib import Path
import csv, gzip, itertools, hashlib, json, re, os, time, urllib.request, sys
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np

here=Path(__file__).resolve().parent
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def write(name, rows):
    with (here/name).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def get_data():
    lock=json.loads((here/'freeze.json').read_text())
    assert sha(here/'protocol.md')==lock['sha256']
    geo=here.parent/'GSE343291_design.txt'
    assert sha(geo)==lock['design_sha256']
    samples={}
    for block in geo.read_text().split('^SAMPLE = ')[1:]:
        hit=re.search('!Sample_description = column name in (Klf.+?csv): (.+)',block)
        if not hit:continue
        sheet,col=hit.groups()
        assert col not in samples
        samples[col]=dict(col=col,sheet=sheet,gsm=block.splitlines()[0],
                          library=re.search('Library name: (.+)',block)[1],
                          batch=int(re.search('batch: ([0-9]+)',block)[1]),
                          biosample=re.search('biosample/(SAMN[0-9]+)',block)[1],
                          vector=re.search('treatment: (.+)',block)[1])
    assert len(samples)==len({s['biosample'] for s in samples.values()})==36
    write('sample_map.csv',list(samples.values()))
    matrices={}
    sources=[]
    for sheet in sorted({s['sheet'] for s in samples.values()}):
        file=here/('GSE343291_'+sheet+'.gz')
        url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE343nnn/GSE343291/suppl/'+file.name
        if not file.exists():
            file.write_bytes(urllib.request.urlopen(url,timeout=60).read())
        with gzip.open(file,'rt') as f:
            reader=csv.reader(f)
            cols=next(reader)[1:-1]
            assert set(cols)=={i for i,s in samples.items() if s['sheet']==sheet}
            data=list(reader)
        counts=np.array([row[1:-1] for row in data],dtype=float).T
        assert np.all(np.isfinite(counts)) and counts.min()>=0 and np.min(counts.sum(1))>0
        matrices.update(dict(zip(cols,np.log1p(10000*counts/counts.sum(1)[:,None]))))
        sources.append(dict(url=url,sha256=sha(file),rows=len(data),distinct_ids=len(set(r[0] for r in data)),samples=len(cols)))
    if (here/'source_hashes.json').exists():
        assert sources==json.loads((here/'source_hashes.json').read_text())
    (here/'source_hashes.json').write_text(json.dumps(sources,indent=2))
    return matrices,samples
def partitions(batch):
    panels=np.unique(batch)
    arms=range(batch.shape[0])
    for block in [None]+list(panels):
        valid=np.ones_like(batch,dtype=bool) if block is None else batch==block
        if np.min(valid.sum(1))<2:continue
        for assignment in itertools.product(*[np.flatnonzero(v) for v in valid]):
            test=np.zeros_like(valid)
            test[list(arms),assignment]=True
            yield 'all' if block is None else 'within_'+str(block), valid & ~test, test
    for block in panels:
        mask=batch==block
        if min(mask.sum(1).min(),(~mask).sum(1).min())>0:
            yield 'whole_batch',~mask,mask
def run():
    start=time.perf_counter()
    raw,samples=get_data()
    rows=[]
    max_diff=0.
    for panel,prefixes in [('mCherry',['Klf9_','Klf13_','Klf913_','ScrR_']),
                            ('GFP_P20',['Klf67_20','Klf913_20','ScrGFP_20']),
                            ('GFP_P10',['Klf67_10','ScrGFP_10'])]:
        cols=np.array([[p+a for a in 'ABCD'] for p in prefixes])
        batch=np.array([[samples[x]['batch'] for x in g] for g in cols])
        y=np.stack([raw[x] for x in cols.flat])
        s=y@y.T/y.shape[1]
        ids=np.arange(cols.size).reshape(cols.shape)
        n=len(prefixes)-1
        for k,(mode,train,test) in enumerate(partitions(batch)):
            assert not np.any(train & test)
            # Contrasts computed directly from disjoint whole-animal expression vectors.
            def arm_means(mask):return np.stack([y[i[m]].mean(0) for i,m in zip(ids,mask)])
            a,b=arm_means(train),arm_means(test)
            for reference in (['Scramble','other_KD'] if n>1 else ['Scramble']):
                def diff(x):
                    baseline=x[-1] if reference=='Scramble' else (x[:-1].sum(0)-x[:-1])/(n-1)
                    return x[:-1]-baseline
                fit,truth=diff(a),diff(b)
                shared=fit.mean(0)
                if reference=='other_KD':assert np.max(np.abs(shared))<1e-12
                # Independently construct contrast coefficients and evaluate the full
                # squared loss from the per-sample Gram matrix, without expression centring.
                def coefficients(mask):
                    w=np.zeros((n,cols.size))
                    for group in range(n):
                        mine=ids[group,mask[group]]
                        w[group,mine]=1/len(mine)
                        others=[n] if reference=='Scramble' else [j for j in range(n) if j!=group]
                        for j in others:
                            control=ids[j,mask[j]]
                            w[group,control]=-1/(len(control)*len(others))
                    return w
                ct,cv=coefficients(train),coefficients(test)
                for g in range(n):
                    row=dict(panel=panel,mode=mode,fold=k,reference=reference,
                             intervention=prefixes[g].split('_')[0],
                             train='|'.join(cols[train]),test='|'.join(cols[test]))
                    for key,err,weights in [('zero',truth[g],cv[g]),('pooled',truth[g]-shared,cv[g]-ct.mean(0)),('same',truth[g]-fit[g],cv[g]-ct[g])]:
                        row[key]=float(np.mean(err**2))
                        max_diff=max(max_diff,abs(row[key]-float(weights@s@weights)))
                    rows.append(row)
    assert max_diff<1e-12
    write('splits.csv',rows)
    out=[]
    for key in sorted({(r['panel'],r['mode'],r['reference']) for r in rows}):
        group=[r for r in rows if (r['panel'],r['mode'],r['reference'])==key]
        for name in ['panel_mean']+sorted({x['intervention'] for x in group}):
            records=[x for x in group if name=='panel_mean' or x['intervention']==name]
            scores={k:float(np.mean([x[k] for x in records])) for k in ('zero','pooled','same')}
            out.append(dict(panel=key[0],mode=key[1],reference=key[2],intervention=name,
                            assignments=len({x['fold'] for x in records}),**scores,
                            **{k+'_gain_pct':100*(1-scores[k]/scores['zero']) for k in ('pooled','same')}))
    write('scores.csv',out)
    summary=dict(samples=len(raw),loss_rows=len(rows),max_absolute_disagreement=max_diff,
                 compute_seconds=time.perf_counter()-start,python=sys.version,numpy=np.__version__)
    (here/'check.json').write_text(json.dumps(summary,indent=2))
    print(summary,flush=True)
if __name__=='__main__': run()

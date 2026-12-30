"""Independent rank, cutoff, registry and pooled metric checks for the locked development run."""
from pathlib import Path
from collections import defaultdict
import json, csv, sys, time, hashlib, math, os, zipfile
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
if not __debug__:raise RuntimeError('Checks required')
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def obj(p):return json.loads(p.read_text('utf-8-sig'))
def unit(a):return a/np.linalg.norm(a,axis=1,keepdims=True)
def verify(src,keys,genes,rna):
    start=time.perf_counter()
    root=Path(__file__).resolve().parent
    auth=obj(root/'freeze.json')
    audit=obj(src/'audit.json')
    assert sha(root/'freeze.json')==audit['freeze']
    assert {k:sha(p) for k,p in dict(keys=keys,genes=genes,rna=rna).items()}==auth['inputs']
    assert all(sha(src/p)==v for p,v in audit['sha256'].items())
    assert sha(src/'input_audit.json')==audit['input_audit']
    registry=load(src/'registry.csv');rows=load(keys);genes=load(genes)
    assert len(registry)==462
    m=np.array([r['source'] for r in registry])
    t=np.array([r['target'] for r in registry])
    p=np.array([r['panel'] for r in registry])
    a=np.array([int(r['treatment']) for r in registry])
    b=np.array([int(r['control']) for r in registry])
    assert sorted(set(a)|set(b))==obj(src/'input_audit.json')['loaded_rows']
    for i in range(462):
        assert rows[a[i]]['source']==m[i]==rows[b[i]]['source']
        assert rows[b[i]]['gene_target']=='Non_target' and rows[b[i]]['control_half']=='1'
        assert rows[a[i]]['gene_target']==t[i] and rows[a[i]]['target_fold']==p[i]
    keep=[i for i,z in enumerate(genes) if z['gene_name'] not in set(t)]
    assert len(keep)==18916
    with zipfile.ZipFile(rna) as f,f.open('means.npy') as stream:
        version=np.lib.format.read_magic(stream)
        header={(1,0):np.lib.format.read_array_header_1_0,(2,0):np.lib.format.read_array_header_2_0}[version]
        shape,fortran,kind=header(stream)
        assert shape==(480,19070) and not fortran and kind.kind=='f'
        start_at=stream.tell();size=19070*kind.itemsize
        vectors={}
        for r in sorted(set(a)|set(b)):
            stream.seek(start_at+int(r)*size)
            vectors[r]=np.frombuffer(stream.read(size),dtype=kind)[keep].astype(float)
    x=np.array([vectors[i]-vectors[j] for i,j in zip(a,b)])
    del vectors
    cuts={};inner=defaultdict(list)
    for entry in load(src/'calibration.csv'):
        i=int(entry['i'])
        assert entry['inner_mouse']==m[i]!=entry['outer_mouse'] and p[i]!=entry['panel']
        assert t[i]!='Safe_target_86'
        block=int(hashlib.sha256(t[i].encode()).hexdigest(),16)%10
        assert block==int(entry['block'])
        for method in ('centroid','centered','nearest','ridge'):
            inner[entry['outer_mouse'],entry['panel'],method].append((i,float(entry[method])))
    for row in load(src/'thresholds.csv'):
        if row['draw']!='0':continue
        key=(row['mouse'],row['panel'],row['method'])
        targets,vals=zip(*inner[key]);alpha=float(row['alpha'])
        valid=(m!=key[0])&(p!=key[1])&(t!='Safe_target_86')
        assert sorted(targets)==np.where(valid)[0].tolist()
        cut=sorted(vals)[math.ceil((1-alpha)*len(vals))-1] if alpha<1 else -np.inf
        if alpha<1:assert cut==float(row['cutoff'])
        assert int(row['calibration_accepts'])==sum(v>cut for v in vals)
        cuts[(*key,row['alpha'])]=cut
    estimates={};ranks=defaultdict(list)
    for row in load(src/'ranks.csv'):ranks[row['mouse'],row['excluded']].append(row)
    max_err=0.0
    for (animal,panel),portion in ranks.items():
        fit=(m!=animal)&(p!=panel)&(t!='Safe_target_86')
        y=x[fit];labels=t[fit]
        ix=sorted({int(r['i']) for r in portion});z=x[ix]
        assert (m[ix]==animal).all()
        names=np.unique(labels)
        groups=[np.where(labels==c)[0] for c in names]
        C=np.array([y[j].mean(axis=0) for j in groups])
        mu=y.mean(axis=0)
        Y=unit(y);Z=unit(z)
        K=Z@Y.T
        scores={
          'centroid': unit(z)@unit(C).T,
          'centered': unit(z-mu)@unit(C-mu).T,
          'nearest':np.array([K[:,j].max(axis=1) for j in groups]).T,
          'ridge':K@np.linalg.solve(Y@Y.T+np.eye(len(y)),(labels[:,None]==names).astype(float))}
        for row in portion:
            cand=row['names'].split('|')
            assert sorted(cand)==names.tolist()
            q=int(row['i']);v=np.fromstring(row['scores'],sep='|')
            assert np.all(v[:-1]>=v[1:])
            new=scores[row['method']][ix.index(q)]
            err=np.max(abs(new-v[np.argsort(cand)]));max_err=max(max_err,float(err))
            assert err<1e-11
            estimates[animal,panel,row['method'],q]=(cand,v)
    summary=defaultdict(list)
    for r in load(src/'predictions.csv'):
        k=r['mouse'],r['excluded'],r['method'];i=int(r['i'])
        names,vals=estimates[(*k,i)]
        cut=cuts[(*k,r['alpha'])] if k[1] else -np.inf
        size=int(sum(vals>cut));rank=names.index(t[i])+1 if t[i] in names else 0
        assert r['target']==t[i] and rank==int(r['rank']) and size==int(r['size'])
        role='safety' if t[i]=='Safe_target_86' else 'unknown' if p[i]==k[1] else 'known' if rank else 'absent'
        assert r['role']==role
        for animal in ('ALL',k[0]):
            summary[r['mode'],r['method'],r['alpha'],role,animal].append((i,rank,size))
    for r in load(src/'observed.csv'):
        role=r['role'];data=summary[r['mode'],r['method'],r['alpha'],role,r['mouse']]
        n=len(data)
        assert n==int(r['n'])
        if role!='safety':assert len(set(i for i,_,_ in data))==n
        if r['mouse']=='ALL' and role=='unknown':assert n==460
        assert sum(h>0 for _,_,h in data)==int(r['accepts'])
        if role=='known':
            assert sum(q==1 and h>0 for _,q,h in data)==int(r['correct_accepts'])
            assert sum(q==1 for _,q,h in data)/n==float(r['top1'])
    verified=dict(maximum_absolute_score_error=max_err,rank_vectors=len(estimates),inner_cutoffs=len(cuts),
                  summary_rows=len(summary),elapsed_s=time.perf_counter()-start,
                  audit=sha(src/'audit.json'),code=sha(Path(__file__)),external_test_opened=False)
    print(verified)
    (src/'verification.json').write_text(json.dumps(verified,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':verify(*map(Path,sys.argv[1:]))

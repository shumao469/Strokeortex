"""KLF development retrieval from measured responses using real Scramble queries."""
from pathlib import Path
import csv,hashlib,json,datetime,gzip,os,itertools,time,sys,statistics
from collections import defaultdict
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
if not __debug__:raise RuntimeError('Integrity assertions required')
P=Path(__file__).resolve().parent
DATA=P.parent
SOURCES=('sample_map.csv','GSE343291_Klf9_13_913_counts.csv.gz','GSE343291_Klf_P10_P20_counts.csv.gz')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def stamp():return datetime.datetime.now().astimezone().isoformat()
def put(p,r):p.write_text(json.dumps(r,allow_nan=False,indent=2)+'\n',encoding='utf8')
def write(p,rows):
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def pins():
    return {p.name:sha(p) for p in [P/'run.py',P/'protocol.md']+[DATA/n for n in SOURCES]}
def summarize(rows,keys):
    buckets=defaultdict(list)
    for r in rows:
        for mode in ['all']+(['evaluation_batch_match'] if r['same_batch'] else []):
            buckets[(mode,)+tuple(r[k] for k in keys)].append(r)
    ans=[]
    for k,rs in buckets.items():
        a=dict(zip(['support']+keys,k))
        n=len(rs);acc=sum(r['size']>0 for r in rs);known=a['role']=='known'
        corr=sum(r['size']>0 and r['hit'] for r in rs)
        ans.append(dict(**a,unique_queries=len({r['query'] for r in rs}),decisions=n,
                    top1=sum(r['hit'] for r in rs)/n if known else None,
                    correct_accepted=corr/n if known else None,acceptance=acc/n,
                    set_recall=sum(r['contains'] for r in rs)/n if known else None,
                    mean_set_size=sum(r['size'] for r in rs)/n,
                    risk=1-corr/acc if known and acc else None))
    return ans
def study(file,panel,arms,meta,out,ledger):
    names=[g+j for g in arms for j in 'ABCD']
    n=len(arms)-1
    with gzip.open(file,'rt',encoding='utf-8-sig',newline='') as f:
        reader=csv.reader(f);header=next(reader)
        idx=[header.index(z) for z in names];data=list(reader)
    assert len(data)==len(set(r[0] for r in data))==55416
    assert all(meta[x]['sheet'] in file.name for x in names)
    y=np.array([[r[j] for j in idx] for r in data],float).T
    assert np.isfinite(y).all() and np.min(y)>=0 and np.min(y.sum(1))>0
    y=np.log1p(y*10000/y.sum(1,keepdims=True))
    mask=np.array([r[-1].lower() not in ('klf6','klf7','klf9','klf13') for r in data])
    assert set(r[-1].lower() for r,h in zip(data,mask) if not h)=={'klf6','klf7','klf9','klf13'}
    basis=np.eye(len(names))
    arms_idx=np.arange(len(names)).reshape(n+1,4)
    readouts=[];worst=0.
    for axis,keep in [('downstream',mask),('all',np.ones_like(mask))]:
        x=y[:,keep];gram=x@x.T
        # Precompute every admissible training and query contrast for an independent check.
        for rule in ('single','pair_max'):
            for pr,(a,b,c,d) in enumerate(itertools.permutations(arms_idx[-1])):
                fit=basis[a] if rule=='single' else (basis[a]+basis[b])/2
                templates=[];tests=[]
                for i,row in enumerate(arms_idx[:-1]):
                    for sample in row:
                        templates.append((basis[row[row!=sample]]).mean(0)-fit)
                        tests.append(basis[sample]-basis[c])
                tests.extend([basis[d]-basis[c],basis[b]-basis[a],basis[a]-basis[b]])
                T=np.array(templates);Q=np.array(tests)
                def normalized(z):return z/np.linalg.norm(z,axis=1,keepdims=True)
                # Direct sample mean calculation, with distinct implementation of indexing.
                x0=x[a] if rule=='single' else x[[a,b]].mean(0)
                direct=np.stack([np.delete(x[block],j,axis=0).mean(0)-x0 for block in arms_idx[:-1] for j in range(4)])
                q=np.vstack([x[:4*n]-x[c],x[d]-x[c],x[b]-x[a],x[a]-x[b]])
                cosine=normalized(q)@normalized(direct).T
                check=(Q@gram@T.T)/np.sqrt(np.outer((Q@gram*Q).sum(1),(T@gram*T).sum(1)))
                err=float(np.max(abs(cosine-check)));worst=max(worst,err)
                assert np.isfinite(cosine).all() and err<1e-10
                for fold,held in enumerate(itertools.product(*arms_idx[:-1])):
                    for omitted in range(-1,n):
                        cand=[j for j in range(n) if j!=omitted]
                        cols=[held[j] for j in cand]
                        training=[r for j in cand for r in arms_idx[j] if r!=held[j]]
                        assert not set(training+[a,b])&set([*held,c,d])
                        if omitted>=0:assert not set(training)&set(arms_idx[omitted])
                        cutoff=float(cosine[-2,cols].max()) if rule=='single' else float(cosine[-2:,cols].max())
                        dictionary='full' if omitted==-1 else arms[omitted].rstrip('_')
                        for j,u in enumerate((*held,d)):
                            role='negative' if j==n else 'unknown' if j==omitted else 'known'
                            vals=cosine[u if j<n else -3,cols]
                            best=cand[int(np.argmax(vals))]
                            accepted=vals>cutoff
                            readouts.append(dict(panel=panel,axis=axis,rule=rule,dictionary=dictionary,
                                allocation=pr,fold=fold,train_reference=names[a],calibration=names[b],
                                eval_reference=names[c],negative=names[d],training='|'.join(names[r] for r in training),
                                query=names[u],arm=arms[j].rstrip('_'),role=role,
                                same_batch=int(meta[names[c]]['batch']==meta[names[u]]['batch']),
                                n_candidates=len(cand),cutoff=cutoff,max_score=float(vals.max()),top1=arms[best].rstrip('_'),
                                hit=int(best==j),size=int(accepted.sum()),
                                contains=int(j in cand and accepted[cand.index(j)])))
    ledger.append(dict(panel=panel,genes=y.shape[1],downstream=int(mask.sum()),axis_omissions=int((~mask).sum()),
                       unique_treated=4*n,unique_scramble=4,maximum_cosine_error=worst,decisions=len(readouts)))
    return readouts
def run(out):
    start=time.perf_counter()
    lock=json.loads((P/'freeze.json').read_text())
    assert lock['pins']==pins()
    out.mkdir(exist_ok=False,parents=True)
    with (DATA/'sample_map.csv').open(encoding='utf-8-sig') as f:meta={r['col']:r for r in csv.DictReader(f)}
    assert len(meta)==len(set(v['gsm'] for v in meta.values()))==len(set(v['biosample'] for v in meta.values()))==36
    audit=[]
    rows=study(DATA/SOURCES[1],'mCherry',['Klf9_','Klf13_','Klf913_','ScrR_'],meta,out,audit)
    rows+=study(DATA/SOURCES[2],'GFP_P20',['Klf67_20','Klf913_20','ScrGFP_20'],meta,out,audit)
    keys=['panel','axis','rule','dictionary','role']
    write(out/'summary.csv',summarize(rows,keys))
    write(out/'by_arm.csv',summarize(rows,keys+['arm']))
    write(out/'by_library.csv',summarize(rows,keys+['arm','query']))
    with gzip.open(out/'decisions.csv.gz','wt',newline='',encoding='utf8',compresslevel=3) as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    assert lock['pins']==pins()
    put(out/'audit.json',dict(at=stamp(),seconds=time.perf_counter()-start,python=sys.version,numpy=np.__version__,
        hash=sha(P/'freeze.json'),panels=audit,files={p.name:sha(p) for p in sorted(out.iterdir())},
        external_test_opened=False,gate_changed=False))
if __name__=='__main__':
    if sys.argv[1]=='freeze':
        assert not (P/'freeze.json').exists()
        put(P/'freeze.json',dict(at=stamp(),pins=pins(),prior_result_known=True))
    elif sys.argv[1]=='run':run(Path(sys.argv[2]).resolve())

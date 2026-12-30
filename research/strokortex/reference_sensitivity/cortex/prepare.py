"""Rebuild the historical contrasts and balanced reference draws from GEO matrices."""
import os, sys, argparse, hashlib, csv, datetime, json, gzip, gc, time, urllib.request, shutil
from pathlib import Path
for var in 'MKL_NUM_THREADS OPENBLAS_NUM_THREADS OMP_NUM_THREADS BLIS_NUM_THREADS NUMEXPR_NUM_THREADS'.split():
    os.environ[var]='1'
import numpy as np
import scipy
from scipy import sparse
from scipy.io import mmread
from threadpoolctl import threadpool_limits
import psutil
if not __debug__: raise RuntimeError('Assertions are required')
P=Path(__file__).resolve().parent
N=32285
DRAWS=16
MARKS='Slc17a7 Gad1 Aqp4 Olig1 Cx3cr1 Cldn5'.split()
ARMS=['random','depth','guides','joint','all_reference','all_positive_and_reference','historical_joint']
def read(p): return json.loads(p.read_text('utf-8-sig'))
def tab(p): return list(csv.DictReader(p.read_text('utf-8-sig').splitlines(),delimiter='\t'))
MAP=tab(P/'guide_map.tsv')
TARGET=[x['paper_target'] for x in MAP]
FILES=read(P/'sources.json')
def hashfile(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def now(): return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
def save(p,d):
    tmp=p.with_suffix('.part')
    tmp.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n','utf-8')
    for i in range(10):
        try: tmp.replace(p);return
        except PermissionError:
            if i==9:raise
            time.sleep(.1)
def source(r,root,download):
    name=r['url'].rsplit('/',1)[1]
    assert name.startswith('GSE334303_') and '/' not in name and '\\' not in name
    path=root/name
    if not path.exists() and download:
        root.mkdir(parents=True,exist_ok=True)
        tmp=path.with_suffix('.download')
        with urllib.request.urlopen(r['url'],timeout=180) as f, tmp.open('wb') as o:
            shutil.copyfileobj(f,o,1<<20)
        assert hashfile(tmp)==r['sha256']
        tmp.replace(path)
    assert path.stat().st_size==r['size'] and hashfile(path)==r['sha256'],name
    return path
def normalize(x,totals):
    x.data=x.data.astype(np.float64)
    for i in range(0,x.shape[1],512):
        j=min(i+512,x.shape[1])
        a=x.data[x.indptr[i]:x.indptr[j]]
        a*=np.repeat(1e4/np.maximum(1,totals[i:j]),np.diff(x.indptr[i:j+1]))
        np.log1p(a,out=a)
def load(b,root,axis,download):
    meta=FILES[b]
    with gzip.open(source(meta['features'],axis,download)) as f: raw=f.read()
    assert hashlib.sha256(raw).hexdigest()==meta['axis_sha256_raw']
    labels=[x.split('\t') for x in raw.decode().splitlines()]
    with gzip.open(source(meta['barcode'],axis,download)) as f: bar=f.read().decode().splitlines()
    assert len(bar)==len(set(bar))==meta['barcodes']
    assert all(x[2]=='Gene Expression' for x in labels[:N])
    assert all(x[2]=='CRISPR Guide Capture' for x in labels[N:])
    names=[x[1] for x in labels[:N]]
    guide=[x[1] for x in labels[N:]]
    assert len(guide)==len(set(guide))==85 and all(names.count(x)==1 for x in TARGET+MARKS)
    mi=np.array([names.index(x) for x in MARKS])
    mt=np.array([j for j,v in enumerate(names) if v.startswith('mt-')])
    own=np.array([names.index(x) for x in TARGET])
    pairs=np.array([[guide.index(x['feature_label_1']),guide.index(x['feature_label_2'])] for x in MAP])
    assert [labels[i][0] for i in own]==[x['Ensembl_GEO'] for x in MAP] and len(mt)==13
    with gzip.open(source(meta['matrix'],root,download)) as f, threadpool_limits(limits=1):
        x=mmread(f)
        assert not f.read().strip()
    assert x.shape==(N+85,len(bar)) and x.data.min()>=0 and x.data.max()<2**31
    if x.data.dtype.kind!='i':
        for i in range(0,len(x.data),1_000_000):
            y=x.data[i:i+1_000_000]
            assert (y==np.rint(y)).all()
    x.data=x.data.astype(np.int32,copy=False)
    nnz=x.nnz
    x=x.tocsc()
    assert x.nnz==nnz and x.has_canonical_format
    g=x[N:].toarray().astype(np.int64)
    r=x[:N]
    del x
    totals=np.asarray(r.sum(0,dtype=np.int64)).ravel()
    base=(totals>0)&(np.asarray(r[mt].sum(0,dtype=np.int64)).ravel()*10<totals)&(g.sum(0)>0)
    gp=g[pairs]
    pos=(gp.max(1)>=3)&base
    ref=(gp.sum(1)==0)&base
    single=pos&(gp.sum(1)==g.sum(0))
    other=(g>0).sum(0)[None,:]-(gp>0).sum(1)
    assert not (pos&ref).any()
    ind=r[mi].toarray()>0
    keep=np.ones(N,bool)
    keep[np.r_[mi,mt,own]]=False
    assert keep.sum()==N-31
    keepcol=(ind.sum(0)==1)&base
    sub=r[:,keepcol][keep].tocsc()
    depths=np.asarray(sub.sum(0,dtype=np.int64)).ravel()
    normalize(r,totals)
    diff=np.zeros((2,12,N)); ok=np.zeros((2,12),bool); ns=[]
    for a,(u,v) in enumerate([(pos,ref),(single,single.any(0)&~single)]):
        s,t=u.sum(1),v.sum(1)
        ok[a]=(s>=8)&(t>=8)
        weights=u.T/np.maximum(s,1)-v.T/np.maximum(t,1)
        delta=(r@weights).T
        delta[np.arange(12),own]=0.
        diff[a,ok[a]]=delta[ok[a]]
        ns.append([s.tolist(),t.tolist()])
    del r
    normalize(sub,depths)
    qc=dict(total=len(bar),pass_qc=int(base.sum()),classified=int((depths>0).sum()),
            guide_assignments=int(pos.sum()),other_guide=int((pos&(other>0)).sum()),counts=ns)
    return (np.array(bar)[keepcol],ind[:,keepcol]&(depths>0),sub,depths,pos[:,keepcol],ref[:,keepcol],other[:,keepcol],diff,ok,own,qc)
def ordered_balanced(pool,positive,z):
    if z is None: return pool[:len(positive)]
    bins,counts=np.unique(z[positive],return_counts=True)
    out=np.concatenate([pool[z[pool]==x][:n] for x,n in zip(bins,counts)])
    assert len(out)==len(positive) and np.array_equal(np.sort(z[out]),np.sort(z[positive]))
    return out
def prepare(b,root,axis,out,download):
    start=time.monotonic()
    bar,valid,r,depth,pos,ref,other,diff,ok,own,qc=load(b,root,axis,download)
    dep=np.floor(np.log2(np.maximum(depth,1))).astype(int)
    guides=np.where(other==0,0,1+np.floor(np.log2(np.maximum(other,1))).astype(int))
    joint=dep[None,:]*100+guides
    ids=[]; profiles=[]; support=[]; controls=[]; mid=[]; checks=0
    for m,marker in enumerate(MARKS):
        kvals=np.flatnonzero(valid[m])
        if not len(kvals):continue
        sub=r[:,kvals]
        records=[]; weights=[]
        for j,t in enumerate(TARGET):
            plus=np.flatnonzero(pos[j,kvals]); minus=np.flatnonzero(ref[j,kvals])
            z=joint[j,kvals]
            def rank(ix):
                return sorted(ix,key=lambda i:hashlib.sha256((b+'|'+t+'|'+bar[kvals[i]]).encode()).digest())
            u=[];v=[]
            for c in np.intersect1d(z[plus],z[minus]):
                a=plus[z[plus]==c];d=minus[z[minus]==c];n=min(len(a),len(d))
                u.extend(rank(a)[:n]);v.extend(rank(d)[:n])
            assert len(u)==len(v) and np.array_equal(z[u],z[v])
            support.append(dict(batch=b,marker=marker,target=t,positive=len(plus),reference=len(minus),pairs=len(u)))
            for mode,(l,w) in enumerate([(plus,minus),(u,v)]):
                if min(len(l),len(w))<8:continue
                vec=np.zeros(len(kvals));vec[l]=1/len(l);vec[w]=-1/len(w)
                weights.append(vec);ids.append((mode,m,j))
            if len(u)>=8:records.append((j,np.array(u),np.array(v),plus,minus))
        if weights: profiles.extend((sub@np.array(weights).T).T)
        if len(records)<3: continue
        # Combine target weights before sparse multiplication to limit disk use.
        mid.append(m)
        weights=np.zeros((DRAWS,len(ARMS),len(kvals)))
        for j,u,v,plus,minus in records:
            n=len(u)
            for k in range(DRAWS):
                rng=np.random.Generator(np.random.PCG64([20261230,int(b[5:]),m,j,k]))
                order=rng.permutation(minus)
                for a,z in enumerate((None,dep[kvals],guides[j,kvals],joint[j,kvals])):
                    chosen=ordered_balanced(order,u,z)
                    assert len(chosen)==n and len(set(chosen))==n and not np.intersect1d(chosen,u).size
                    weights[k,a,u]+=1/n
                    weights[k,a,chosen]-=1/n
                    checks+=1
            weights[:,4,u]+=1/n
            weights[:,4,minus]-=1/len(minus)
            weights[:,5,plus]+=1/len(plus)
            weights[:,5,minus]-=1/len(minus)
            weights[:,6,u]+=1/n
            weights[:,6,v]-=1/n
        weights/=len(records)
        assert np.abs(weights.sum(2)).max()<1e-10
        # The three deterministic anchors are computed once and broadcast.
        w=np.vstack((weights[:,:4].reshape(-1,len(kvals)),weights[0,4:]))
        values=(sub@sparse.csc_matrix(w.T)).toarray().T
        controls.append(values)
    path=out/(b+'.npz')
    with path.with_suffix('.tmp').open('wb') as f:
        np.savez(f,diff=diff,ok=ok,own=own,ids=np.asarray(ids,int).reshape(-1,3),profiles=np.asarray(profiles,float).reshape(-1,N-31),markers=np.asarray(mid,int),controls=np.asarray(controls,float).reshape(-1,DRAWS*4+3,N-31))
    path.with_suffix('.tmp').replace(path)
    return dict(batch=b,seconds=round(time.monotonic()-start,3),qc=qc,support=support,selection_checks=checks,sha256=hashfile(path))
def main():
    a=argparse.ArgumentParser()
    a.add_argument('--data',type=Path,required=True)
    a.add_argument('--axes',type=Path)
    a.add_argument('--out',type=Path,required=True)
    a.add_argument('--download',action='store_true')
    cfg=a.parse_args()
    out=cfg.out
    out.mkdir(exist_ok=True,parents=True)
    start=time.monotonic();done=[]
    def progress(stage,**kw):
        elapsed=time.monotonic()-start
        total=sum(f['matrix']['size'] for f in FILES.values())
        completed=sum(FILES[x]['matrix']['size'] for x in done)
        eta=round(elapsed*(total-completed)/completed,1) if completed else None
        d=dict(stage=stage,updated=now(),pid=os.getpid(),completed=len(done),total=12,elapsed_s=round(elapsed,1),eta_prepare_s=eta,**kw)
        save(out/'status.json',d);print(d,flush=True)
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    else:os.nice(10)
    pins={n:hashfile(P/n) for n in ['protocol.md','sources.json','guide_map.tsv','prepare.py','forecast.py','expected_mode.tsv','expected_definition.tsv']}
    frozen=out/'freeze.json'
    if frozen.exists():assert read(frozen)['pins']==pins
    else:save(frozen,dict(timestamp=now(),pins=pins,scipy=scipy.__version__,numpy=np.__version__,python=sys.version,draws=DRAWS,arms=ARMS))
    try:
        for b in FILES:
            if (out/'STOP').exists():raise InterruptedError()
            progress('aggregate',batch=b)
            rec=out/(b+'.json')
            if rec.exists():assert read(rec)['sha256']==hashfile(out/(b+'.npz'))
            else:save(rec,prepare(b,cfg.data,cfg.axes or cfg.data,out,cfg.download))
            done.append(b);gc.collect();progress('batch_complete',batch=b)
        progress('ready_for_scoring')
    except Exception as e:
        progress('failed',error=repr(e));raise
if __name__=='__main__':main()


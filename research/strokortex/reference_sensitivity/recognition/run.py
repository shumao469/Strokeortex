"""Inverse retrieval and abstention on fixed historical development contrasts."""
import os,sys,csv,hashlib,json,datetime,time,math,argparse,zipfile
from pathlib import Path
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[v]='1'
import numpy as np
if not __debug__:raise RuntimeError('Assertions required')
ROOT=Path(__file__).resolve().parent
PINS={'keys':'f8cca9e299c943beda5e8069dab61b90d40289381824ba6525c075420b1d7851',
      'genes':'5e12e7d835bc8ddcfcf55fda049899df3bdf33be8a450cd8d51936f4432084d5',
      'rna':'795ff8316977a26f4dcf9b04faa826ebfa02b94f38265411c2c4892729d41dde'}
METHODS=('centroid','centered','nearest','ridge')
ALPHA=(0.05,0.01,0.10,0.20,1.0)
PANELS=(1,3,4)
SAFETY='Safe_target_86'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def now():return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
def put(p,obj):
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf8')
    tmp.replace(p)
def write(p,rows):
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def inputs(args,out):
    for k,h in PINS.items():assert sha(getattr(args,k))==h,k
    rows=read(args.keys)
    genes=np.array([row['gene_name'] for row in read(args.genes)])
    treatment=np.array([j for j,r in enumerate(rows) if r['gene_target']!='Non_target'])
    m,t=(np.array([rows[i][f] for i in treatment]) for f in ('source','gene_target'))
    b=np.array([int(rows[i]['target_fold']) for i in treatment])
    nt={r['source']:j for j,r in enumerate(rows) if r['gene_target']=='Non_target' and r['control_half']=='1'}
    refs=np.array([nt[a] for a in m]);active=np.union1d(treatment,refs)
    assert len(rows)==480 and len(treatment)==462 and len(active)==469
    assert len(set(m))==7 and len(set(t))==156 and len(set(zip(m,t)))==462 and len(set(zip(t,b)))==156
    assert len(genes)==len(set(genes))==19070 and set(b)==set(PANELS)
    with zipfile.ZipFile(args.rna) as z,z.open('means.npy') as f:
        version=np.lib.format.read_magic(f)
        shape,f_order,dtype={(1,0):np.lib.format.read_array_header_1_0,(2,0):np.lib.format.read_array_header_2_0}[version](f)
        assert shape==(480,19070) and not f_order and dtype.kind=='f'
        header=f.tell();width=dtype.itemsize*shape[1]
        x=np.empty((len(active),len(genes)))
        for k,j in enumerate(active):
            f.seek(header+int(j)*width)
            x[k]=np.frombuffer(f.read(width),dtype=dtype)
    x=x[np.searchsorted(active,treatment)]-x[np.searchsorted(active,refs)]
    assert np.isfinite(x).all()
    mask=t[:,None]!=genes[None,:]
    a=x*mask;center=a.copy()
    for u in set(m):
        for p in PANELS:
            ii=(m==u)&(b==p)
            center[ii]=(a[ii]-a[ii].sum(0)/mask[ii].sum(0).clip(min=1))*mask[ii]
    mse=[]
    for v in (a,center):
        r=(v*v).sum(1)/mask.sum(1)
        mse.append(float(np.mean([r[t==c].mean() for c in np.unique(t)])))
    np.testing.assert_allclose(mse,[.0034766162906142975,.003245879670069817],rtol=0,atol=1e-13)
    keep=~np.isin(genes,t)
    assert keep.sum()==18916
    put(out/'input_audit.json',dict(loaded_rows=active.tolist(),treated=treatment.tolist(),ntc1=np.unique(refs).tolist(),
                                    zero_mse=mse,pins=PINS,external_opened=False,genes=int(keep.sum())))
    write(out/'registry.csv',[dict(i=i,source=m[i],target=t[i],panel=b[i],treatment=j,control=refs[i]) for i,j in enumerate(treatment)])
    y=np.ascontiguousarray(x[:,keep])
    return m,t,b,y
def unit(x,y,z):
    denom=np.sqrt(np.maximum(y[:,None],0)*np.maximum(z[None,:],0))
    return np.divide(x,denom,out=np.zeros_like(x),where=denom>1e-24)
def score(g,k,t,tr,qq):
    assert not np.intersect1d(tr,qq).size and len(tr)>0
    labels,s=np.unique(t[tr],return_inverse=True)
    h=(s[:,None]==np.arange(len(labels))[None,:]).astype(float)
    u=h/h.sum(0)
    a=g[np.ix_(tr,tr)];v=g[np.ix_(qq,tr)];q=g.diagonal()[qq]
    pred=v@u;mask=(u*(a@u)).sum(0)
    raw=unit(pred,q,mask)
    mu=a.mean(axis=0);bar=mu.mean();meanq=v.mean(axis=1)
    d=mu@u
    centered=unit(pred-meanq[:,None]-d[None,:]+bar,q-2*meanq+bar,mask-2*d+bar)
    qk=k[np.ix_(qq,tr)];kk=k[np.ix_(tr,tr)]
    sort=s.argsort()
    nearest=np.maximum.reduceat(qk[:,sort],np.r_[0,np.flatnonzero(np.diff(s[sort]))+1],axis=1)
    ridge=np.linalg.solve(kk+np.eye(len(tr)),qk.T).T@h
    return labels,np.array([raw,centered,nearest,ridge])
def summary(records,draw):
    grouped={}
    for row in records:
        key=tuple(row[k] for k in ('mode','method','alpha','role'))
        for mouse in ('ALL',row['mouse']):grouped.setdefault((*key,mouse),[]).append(row)
    out=[]
    for (mode,method,alpha,role,mouse),rs in grouped.items():
        n=len(rs);accepted=sum(r['size']>0 for r in rs)
        sizes=sum(r['size'] for r in rs)
        known=role=='known'
        correct=sum(r['rank']==1 and r['size']>0 for r in rs)
        out.append(dict(draw=draw,mode=mode,method=method,alpha=alpha,role=role,mouse=mouse,n=n,
            top1=sum(r['rank']==1 for r in rs)/n if known else None,
            top5=sum(0<r['rank']<=5 for r in rs)/n if known else None,
            mrr=sum(1/r['rank'] for r in rs)/n if known else None,
            correct_accepts=correct if known else None,recall=correct/n if known else None,
            set_recall=sum(0<r['rank']<=r['size'] for r in rs)/n if known else None,
            accepts=accepted,coverage=accepted/n,mean_size=sizes/n,
            size_given_accept=sizes/accepted if accepted else None,
            risk=1-correct/accepted if accepted and known else None))
    return out
def evaluate(m,t,b,g,k,draw,out):
    safe=t==SAFETY
    blocks=np.array([int.from_bytes(hashlib.sha256(a.encode()).digest(),'big')%10 for a in t])
    predictions=[];thresholds=[];calibration=[];scores=[];folds=[]
    for animal in np.unique(m):
        tm=time.perf_counter()
        for pi,p in enumerate((*PANELS,None)):
            mode='closed' if p is None else 'open'
            fit=(m!=animal)&(~safe)
            query=(m==animal)&(~safe)
            if p is not None:
                fit&=b!=p
                query=(m==animal)&(safe|(b==p)|(b==PANELS[(pi+1)%3]))
            tr,qq=map(np.flatnonzero,(fit,query))
            assert not set(m[tr])&set(m[qq])
            if p is not None:assert p not in b[tr]
            if not len(qq):continue
            labels,vals=score(g,k,t,tr,qq)
            assert np.isfinite(vals).all()
            alphas=(1.0,) if p is None else ALPHA
            cut={1.0:np.full(len(METHODS),-np.inf)}
            if p is not None:
                dist=np.full((len(METHODS),len(m)),np.nan)
                for inner in np.unique(m[tr]):
                    z=fit&(m==inner)
                    for block in np.unique(blocks[z]):
                        it=np.flatnonzero(fit&(m!=inner)&(blocks!=block))
                        iq=np.flatnonzero(z&(blocks==block))
                        assert not set(t[it])&set(t[iq]) and not set(m[it])&set(m[iq])
                        library,w=score(g,k,t,it,iq)
                        dist[:,iq]=w.max(axis=2)
                        if not draw:
                            for j in iq:
                                calibration.append(dict(outer_mouse=animal,panel=p,inner_mouse=inner,block=block,i=j,
                                    library_size=len(library),**dict(zip(METHODS,dist[:,j]))))
                assert np.isfinite(dist[:,tr]).all() and np.isnan(dist[:,~fit]).all()
                for alpha in alphas:
                    if alpha<1:
                        cut[alpha]=np.sort(dist[:,tr],axis=1)[:,math.ceil((1-alpha)*len(tr))-1]
                    for h,method in enumerate(METHODS):
                        n=int(np.sum(dist[h,tr]>cut[alpha][h]))
                        assert n<=alpha*len(tr)+1e-9
                        thresholds.append(dict(draw=draw,mouse=animal,panel=p,method=method,alpha=alpha,
                            cutoff=cut[alpha][h] if alpha<1 else 'all',candidates=len(labels),n=len(tr),
                            calibration_accepts=n,calibration_rate=n/len(tr)))
            for h,method in enumerate(METHODS):
                order=np.argsort(-vals[h],axis=1,kind='stable')
                for r,q in enumerate(qq):
                    names=labels[order[r]]
                    ordered=vals[h,r,order[r]]
                    rank=np.flatnonzero(names==t[q])
                    rank=int(rank[0]+1) if rank.size else 0
                    role='safety' if safe[q] else ('unknown' if b[q]==p else ('known' if rank else 'absent'))
                    assert (role=='known')==(rank>0)
                    if not draw:
                        scores.append(dict(mode=mode,mouse=animal,excluded=p,method=method,i=q,
                                           names='|'.join(names),scores='|'.join(map(repr,ordered.tolist()))))
                    for alpha in alphas:
                        size=int(np.sum(ordered>cut[alpha][h]))
                        predictions.append(dict(mode=mode,method=method,alpha=alpha,mouse=animal,i=q,target=t[q],
                            excluded=p,role=role,rank=rank,top_label=names[0],maximum=ordered[0],size=size,
                            candidates=len(names)))
        folds.append(dict(draw=draw,mouse=animal,elapsed_s=time.perf_counter()-tm))
    if not draw:
        write(out/'predictions.csv',predictions);write(out/'calibration.csv',calibration)
        write(out/'ranks.csv',scores)
    return summary(predictions,draw),thresholds,folds
def macro(rows):
    group={}
    for r in rows:
        if r['mouse']!='ALL':
            group.setdefault(tuple(r[k] for k in ('draw','mode','method','alpha','role')),[]).append(r)
    out=[]
    for (draw,mode,method,alpha,role),rs in group.items():
        entry=dict(draw=draw,mode=mode,method=method,alpha=alpha,role=role,mice=len(rs))
        for a in ('top1','top5','mrr','recall','set_recall','coverage','mean_size','size_given_accept','risk'):
            xs=[r[a] for r in rs if r[a] is not None]
            entry[a+'_mice']=len(xs)
            entry[a]=np.mean(xs) if xs else None
        out.append(entry)
    return out
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=('freeze','run'))
    for k in (*PINS,'out'):parser.add_argument('--'+k,type=Path)
    args=parser.parse_args()
    local={n:sha(ROOT/n) for n in ('run.py','protocol.md')}
    lock=ROOT/'freeze.json'
    if args.action=='freeze':
        assert not lock.exists()
        put(lock,dict(at=now(),local=local,inputs=PINS,external_opened=False,prior_development_observed=True,
            seed=2026123003,shuffles=19,methods=METHODS,alpha=ALPHA,scope='Historical restricted TRAIN only'))
        return
    pins=json.loads(lock.read_text('utf8'))
    assert pins['local']==local and pins['inputs']==PINS
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    t0=time.perf_counter()
    def signal(stage,n,**extras):
        s=dict(at=now(),stage=stage,completed=n,total=20,elapsed_s=time.perf_counter()-t0,external_opened=False,
               manuscript_changed=False,gate_changed=False,**extras)
        put(out/'status.json',s);print(s,flush=True)
    signal('loading',0)
    m,t,b,x=inputs(args,out)
    g=x@x.T
    k=unit(g,g.diagonal(),g.diagonal())
    rng=np.random.default_rng(pins['seed'])
    per=[];thresholds=[];times=[];shuffles=[]
    s0=time.perf_counter()
    for draw in range(20):
        tg=t.copy()
        if draw:
            for a in np.unique(m):
                for panel in PANELS:
                    z=(m==a)&(b==panel)&(t!=SAFETY)
                    tg[z]=rng.permutation(t[z])
            shuffles.extend([dict(draw=draw,i=i,target=v) for i,v in enumerate(tg)])
        r,u,f=evaluate(m,tg,b,g,k,draw,out)
        per.extend(r);thresholds.extend(u);times.extend(f)
        if not draw:
            write(out/'observed.csv',r);write(out/'mouse_macro.csv',macro(r))
        signal('assessment',draw+1,remaining_s=(time.perf_counter()-s0)/(draw+1)*(19-draw))
    write(out/'controls.csv',[r for r in per if r['draw']])
    write(out/'controls_mouse_macro.csv',macro([r for r in per if r['draw']]))
    write(out/'thresholds.csv',thresholds);write(out/'fold_seconds.csv',times);write(out/'shuffle_labels.csv',shuffles)
    assert all(sha(ROOT/n)==v for n,v in local.items())
    manifest={p.name:sha(p) for p in sorted(out.glob('*.csv'))}
    put(out/'audit.json',dict(at=now(),inputs=PINS,sha256=manifest,freeze=sha(lock),
                              python=sys.version,numpy=np.__version__,elapsed_s=time.perf_counter()-t0,
                              input_audit=sha(out/'input_audit.json')))
    signal('scored',20)
if __name__=='__main__':main()

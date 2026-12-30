"""Reproduce both human donor stress tests using paired group dot products."""
from pathlib import Path
import os,sys,datetime,csv,json,hashlib,itertools,time,collections
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import numpy as np
P=Path(__file__).resolve().parent
def stamp():return datetime.datetime.now().astimezone().isoformat()
def sha(f):
    with f.open('rb') as s:return hashlib.file_digest(s,'sha256').hexdigest()
def read(p):return json.loads(p.read_text('utf8'))
def save(p,x):
    with p.open('x',encoding='utf8') as s:json.dump(x,s,indent=2,allow_nan=False)
def write(p,rows):
    with p.open('x',newline='',encoding='utf8') as s:
        w=csv.DictWriter(s,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def gain(a,b):return float(100*(1-a/b))
def rank(dist):
    k=dist.shape[-1];assert dist.shape[-2]==k
    gap=dist-np.diagonal(dist,axis1=1,axis2=2)[:,:,None]
    low=np.sum(gap < -1e-12,axis=2)
    ties=np.sum(np.abs(gap)<=1e-12,axis=2)
    return (low==0)/ties,(k-low-ties+.5*(ties-1))/(k-1)
def calc(h,ix):
    # ix = donor x condition array of raw row indices corresponding to assigned labels.
    d,k=ix.shape
    tot=h[ix.T].sum(axis=1)
    obs=tot[:,ix].transpose(1,2,0)
    selfdot=h[ix[:,:,None],ix[:,None,:]]
    pred=(obs-selfdot)/(d-1)
    zero=np.diagonal(selfdot,axis1=1,axis2=2)
    diagonals=np.diagonal(obs,axis1=1,axis2=2)
    norm=(diagonals.sum(axis=0)-2*diagonals+zero)/(d-1)**2
    dist=zero[:,:,None]+norm[:,None,:]-2*pred
    shared=zero+((obs.sum(axis=0).mean()-2*obs.mean(axis=(1,2))+selfdot.mean(axis=(1,2)))/(d-1)**2)[:,None]-2*pred.mean(axis=2)
    top,pairs=rank(dist)
    return np.stack([zero,shared,np.diagonal(dist,axis1=1,axis2=2),top,pairs],axis=2)
def summarize(stat):
    z,s,c,t,p=stat.mean(axis=0)
    return dict(zero_mse=z,shared_mse=s,same_mse=c,gain_vs_same_pct=gain(s,c),gain_vs_zero_pct=gain(s,z),same_vs_zero_pct=gain(c,z),top1_pct=100*t,pairwise_pct=100*p)
def perm_sample(h,ix,seed):
    # Independent label permutation within donors. Grouped sums yield refits for all tests.
    d,k=ix.shape; random=np.random.default_rng(seed)
    out=[]
    # Shuffle all assignments within donor and place each candidate vector in permuted order.
    sub=np.arange(d)[:,None]*k
    for b in range(1999):
        q=random.permuted(ix,axis=1)
        H=h[q.T].sum(axis=1)
        obs=H[:,q].transpose(1,2,0)
        own=h[q[:,:,None],q[:,None,:]]
        dot=np.diagonal(obs,axis1=1,axis2=2);z=np.diagonal(own,axis1=1,axis2=2)
        norm=(dot.sum(axis=0)-2*dot+z)/(d-1)**2
        dist=z[:,:,None]+norm[:,None,:]-2*(obs-own)/(d-1)
        t,p=rank(dist)
        if b<2:
            vv=calc(h,q)
            assert np.array_equal(t,vv[:,:,3]) and np.array_equal(p,vv[:,:,4])
        out.append((float(t.mean()*100),float(p.mean()*100)))
    return np.asarray(out)
def run(dest):
    dest.mkdir()
    started=time.monotonic()
    donor=[]; deletion=[];condition=[]; overall=[]; null_rows=[]; tests=[]
    for source,seed in [('GSE186301',20261230),('Parse10M',20261231)]:
        with np.load(P/(source+'.npz'),allow_pickle=False) as a:
            ds=a['donors'].tolist();ls=a['labels'].tolist();d=len(ds);k=len(ls);g=int(a['genes'])
            n=a['null'];m=float(a['overall_null']);idx=np.tril_indices(d*k);h=np.zeros((d*k,d*k))
            h[idx]=a['lower'];h[idx[::-1]]=a['lower']
        ix=np.arange(d*k).reshape(d,k);v=calc(h,ix);mean=v.mean(axis=1)
        sd=summarize(mean)
        print(stamp(),source,sd,flush=True)
        for j,name in enumerate(ds):
            donor.append(dict(source=source,held_donor=name,units=k,genes=g,null_mse=float(n[j]),**summarize(v[j])))
            for l,c in enumerate(ls):
                z,a,b,t,p=v[j,l]
                condition.append(dict(source=source,held_donor=name,condition=c,zero_mse=z,shared_mse=a,same_mse=b,top1=t,pairwise=p))
            deletion.append(dict(source=source,omitted=name,**summarize(calc(h,np.delete(ix,j,axis=0)).mean(axis=1))))
        w=np.random.default_rng(20261229).exponential(size=(20000,d));w/=w.sum(axis=1,keepdims=True)
        z,a,b,t,p=(w@mean).T
        row=dict(source=source,donors=d,conditions=k,units=d*k,genes=g,reference_null_mse=m,chance_top1_pct=100/k,donor_wins_vs_same=int((mean[:,1]<mean[:,2]).sum()),**sd)
        for label,vals in [('gain_vs_same_pct',100*(1-a/b)),('gain_vs_zero_pct',100*(1-a/z)),('same_vs_zero_pct',100*(1-b/z)),('top1_pct',100*t),('pairwise_pct',100*p)]:
            row[label+'_p025'],row[label+'_p975']=np.quantile(vals,[.025,.975])
            omit=[x[label] for x in deletion if x['source']==source]
            row[label+'_drop_min']=min(omit);row[label+'_drop_max']=max(omit)
        overall.append(row)
        perms=perm_sample(h,ix,seed)
        for i,(tt,pp) in enumerate(perms):null_rows.append(dict(source=source,index=i+1,top1_pct=tt,pairwise_pct=pp))
        for j,name in enumerate(('top1_pct','pairwise_pct')):
            b=int((perms[:,j]>=sd[name]-1.e-10).sum())
            tests.append(dict(source=source,metric=name,estimate=sd[name],permutation_mean=perms[:,j].mean(),n=1999,at_least=b,p=(1+b)/2000))
        print(source,stamp(),tests[-2:],flush=True)
    ptr=0.
    for i,t in enumerate(sorted(tests,key=lambda x:x['p'])):
        ptr=max(ptr,(len(tests)-i)*t['p']);t['holm']=min(1.,ptr)
    for key,items in [('summary',overall),('per_donor',donor),('queries',condition),('delete_donor',deletion),('permutation_draws',null_rows),('tests',tests)]:write(dest/(key+'.csv'),items)
    save(dest/'run.json',dict(completed=stamp(),elapsed=time.monotonic()-started,python=sys.version,numpy=np.__version__,protocol=sha(P/'protocol.md'),files={f.name:sha(f) for f in dest.glob('*.csv')}))

    for expected in (P/'expected').glob('*.csv'):
        with expected.open(encoding='utf8') as f,(dest/expected.name).open(encoding='utf8') as g:
            a,b=list(csv.DictReader(f)),list(csv.DictReader(g))
        assert len(a)==len(b)
        for row,actual in zip(a,b):
            assert row.keys()==actual.keys()
            for k,z in row.items():
                if z!=actual[k]:assert abs(float(z)-float(actual[k]))<1.e-7,(k,z,actual[k])
    print('Verified six tables and all numeric and text fields.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions are required')
    if len(sys.argv)!=2:raise RuntimeError('Provide a new output folder name')
    run(P/sys.argv[1])

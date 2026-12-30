from pathlib import Path
import json,os,csv,gzip,hashlib,itertools as it,sys,time
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
if not __debug__:raise ValueError()
p=Path(__file__).resolve().parent
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def write(f,rows):
    with f.open('w',newline='') as s:
        w=csv.DictWriter(s,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def analyze(name,arms,path,samples):
    n=len(arms)-1
    labels=[a+s for a in arms for s in "ABCD"]
    with gzip.open(path,'rt') as f:
        rr=csv.reader(f);hdr=next(rr)
        indices=[hdr.index(y) for y in labels]
        raw=list(rr)
    x=np.array([[float(r[h]) for h in indices] for r in raw]).T
    x=np.log1p(10000*x/x.sum(1,keepdims=True))[:,[r[-1].lower() not in ('klf6','klf7','klf9','klf13') for r in raw]]
    G=x@x.T
    ref=list(it.permutations(range(4*n,4*n+4),2))
    a,c=np.array(ref).T
    classes=np.repeat(np.arange(n),4)
    batches=np.array([samples[s]['batch'] for s in labels[:-4]])
    blocks=[np.where(batches==b)[0] for b in np.unique(batches)]
    options=[sorted(set(it.permutations(classes[j]))) for j in blocks]
    M=np.eye(len(labels))
    R=[]
    for k,assign in enumerate(it.product(*options)):
        lab=classes.copy()
        for j,s in zip(blocks,assign):lab[j]=s
        ids=np.stack([np.flatnonzero(lab==g) for g in range(n)])
        hold=np.array(list(it.product(*ids)))
        refs=M[hold]
        T=(M[ids].sum(1)[None,:,:]-refs)/3
        T=T[:,None,:,:]-M[a][None,:,None,:]
        Q=refs[:,None,:,:]-M[c][None,:,None,:]
        dots=(Q@G)@T.swapaxes(-1,-2)
        s=dots/np.sqrt(((Q@G)*Q).sum(-1)[...,None]*((T@G)*T).sum(-1)[...,None,:])
        acc=(s.argmax(-1)==np.arange(n)).mean()
        R.append(dict(panel=name,assignment=k,groups='|'.join(arms[z].rstrip('_') for z in lab),
            observed=int(np.array_equal(lab,classes)),accuracy=float(acc)))
    best,=[r['accuracy'] for r in R if r['observed']]
    vals=[r['accuracy'] for r in R]
    target,=[float(r['top1']) for r in csv.DictReader((p/'complete/summary.csv').open()) if r['panel']==name
        and r['role']=='known' and r['dictionary']=='full' and r['support']=='all' and r['axis']=='downstream' and r['rule']=='single']
    assert abs(best-target)<1e-12
    return R,dict(panel=name,observed=best,arrangements=len(R),permutation_mean=float(np.mean(vals)),
                 greater_equal=sum(v>=best-1e-12 for v in vals),
                 conditional_tail=sum(v>=best-1e-12 for v in vals)/len(vals))
if __name__=='__main__':
    start=time.monotonic()
    files=[p/'permutation.py',p/'permutation_protocol.md',p/'freeze.json']
    freeze={f.name:sha(f) for f in files}
    if sys.argv[1]=='freeze':
        with (p/'permutation_freeze.json').open('x') as f:json.dump(dict(time=time.time(),pins=freeze,prior_scores_known=True),f)
        sys.exit()
    assert freeze==json.loads((p/'permutation_freeze.json').read_text())['pins']
    for key,v in json.loads((p/'freeze.json').read_text())['pins'].items():
        assert sha((p/key) if (p/key).is_file() else p.parent/key)==v
    sam={r['col']:r for r in csv.DictReader((p.parent/'sample_map.csv').open())}
    perm=[];summ=[]
    for name,arms,f in [('mCherry',['Klf9_','Klf13_','Klf913_','ScrR_'],'GSE343291_Klf9_13_913_counts.csv.gz'),
                        ('GFP_P20',['Klf67_20','Klf913_20','ScrGFP_20'],'GSE343291_Klf_P10_P20_counts.csv.gz')]:
        a,b=analyze(name,arms,p.parent/f,sam);perm.extend(a);summ.append(b)
    hi=0
    for i,r in enumerate(sorted(summ,key=lambda r:r['conditional_tail'])):
        hi=max(hi,(2-i)*r['conditional_tail']);r['holm_two']=min(1.,hi)
    print(summ,time.monotonic()-start)
    write(p/'complete/permutation.csv',perm);write(p/'complete/permutation_summary.csv',summ)

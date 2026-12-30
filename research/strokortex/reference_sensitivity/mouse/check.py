"""Rebuild all template and reference means directly from sample counts."""
from pathlib import Path
import os,csv,hashlib,json,sys,math
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
P=Path(__file__).resolve().parent
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def check(k):
    p=P/k
    result=json.loads((p/'audit.json').read_text())
    receipt=json.loads((p/'seal.json').read_text())
    assert result['losses']==sha(p/'losses.csv') and receipt['predictions']==sha(p/'sealed.npy')
    source={r['sample']:r for r in rows(p/'map.csv')}
    X={};mask=[g not in result['masked'] for g in (p/'features.txt').read_text().splitlines()]
    for i in (1,2):
        groups=rows(p/f'units{i}.csv')
        y=np.memmap(p/f'counts{i}.bin',dtype='<f8',mode='r',shape=(len(groups),len(mask)))
        for g,vec in zip(groups,y):
            if i==1 or int(g['n'])>=20:X.setdefault(g['population'],{})[g['sample']]=np.log1p(vec[mask]/vec.sum()*1e4)
    def delta(m,ids,arm,x):
        group=source[m]
        valid=[s for s in ids if source[s]['lib']==group['lib']]
        a=[s for s in valid if source[s]['gene'] not in (group['gene'],'WT')]
        b=[s for s in valid if source[s]['gene']=='WT']
        c=[s for s in b if source[s]['sex']==group['sex']]
        if not a or not c:return None
        return x[m]-np.mean([x[s] for s in {'A':a,'B':b,'C':c}[arm]],axis=0)
    Y=np.load(p/'sealed.npy',mmap_mode='r',allow_pickle=False)
    losses=rows(p/'losses.csv')
    assert len(losses)==len(Y)==result['rows']
    worst=0.
    for pred,d in zip(Y,losses):
        x=X[d['population']];test=d['sample'];lib=d['library'];t=d['target'];arm=d['reference']
        assert source[test]['lib']==lib and source[test]['gene']==t
        train=[s for s in x if source[s]['lib']!=lib and (d['split']=='library' or source[s]['gene']!=t)]
        means=[]
        for h in sorted({source[s]['lib'] for s in train}):
            a=[delta(s,train,arm,x) for s in train if source[s]['lib']==h and source[s]['gene']!='WT' and (d['method']=='shared' or source[s]['gene']==t)]
            a=[s for s in a if s is not None]
            if a:means.append(np.mean(a,axis=0))
        y=np.mean(means,axis=0) if means else np.zeros_like(pred)
        actual=delta(test,list(x),arm,x)
        worst=max(worst,float(np.max(np.abs(pred-y))),abs(float(np.mean((y-actual)**2))-float(d['model'])),abs(float(np.mean(actual**2))-float(d['zero'])))
        assert int(d['fallback'])==int(not means)
    assert worst<1e-11
    audit={'stage':k,'scored_rows':len(Y),'maximum_discrepancy':worst,'uses_raw_pseudobulk_counts':True,'source_code':sha(Path(__file__))}
    (p/'direct_replay.json').write_text(json.dumps(audit,indent=2));print(audit)
for k in sys.argv[1:] or ['p14','p4','e14']:check(k)

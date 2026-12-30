"""Matched cross-library reference experiment. No display generation."""
import csv,json,sys,math,os,re,hashlib,time,datetime
from pathlib import Path
from collections import defaultdict,Counter
for env in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[env]='1'
import numpy as np
P=Path(__file__).resolve().parent
age,stage=sys.argv[1:3];o=P/age
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def stamp():return datetime.datetime.now().astimezone().isoformat()
def dump(p,d):p.write_text(json.dumps(d,indent=2,allow_nan=False),encoding='utf-8')
t=time.monotonic()
ages={'p14':'CTX (L); P14','e14':'Forebrain; e14.5','p4':'CTX (L); P4'}
rows=[r for r in read(P.parent/'screen/GSE328363_samples.csv') if r['Tissue_Type']==ages[age] and not r['exclude']]
assert len({r['Sample_ID'] for r in rows})==len(rows)
meta={}
for r in rows:
    g,sex=map(str.strip,r['Genotype_Sex'].split(';'))
    gene='WT' if g=='C57BL6/J' else re.match('[A-Za-z0-9]+',g)[0]
    meta[r['Sample_ID']]=dict(sex=sex,gene=gene,lib=r['Multiplex_ID'],tag=r['InternalSample_name'])
if stage=='map':
    obs=read(o/'metadata_combinations.csv')
    def canonical(s):return s.strip().lstrip('#')
    options=[]
    for field in ['sample','sample_id','Sample_ID','sample_name','Sample','sampleID','animal_id','animal','mouse','individual','orig.ident']:
        if field not in obs[0]:continue
        keys=sorted({x[field] for x in obs})
        for src in ['Sample_ID','InternalSample_name']:
            idx={canonical(r[src]):r['Sample_ID'] for r in rows}
            if len(idx)==len(rows) and set(map(canonical,keys))<=set(idx) and len(keys)>=2:
                options.append((field,src,{k:idx[canonical(k)] for k in keys}))
    assert options,('Unrecognized ID field',obs[0])
    field,source,mapping=options[0]
    for f,_,mp in options[1:]:assert all(mp[r[f]]==mapping[r[field]] for r in obs)
    assert len(set(mapping.values()))==len(mapping)
    source_rows={r['Sample_ID']:r for r in rows}
    for r in obs:
        m=meta[mapping[r[field]]]
        book=source_rows[mapping[r[field]]]
        for name,key in [('multiplex_id','Multiplex_ID'),('InternalSample_name','InternalSample_name'),('Used_Hash','Used_Hash')]:
            assert r[name]==book[key],(name,r[name],book[key])
        if 'sex' in r:assert r['sex'].lower()[:1]==m['sex'],(r,m)
        if 'genotype' in r:
            g=r['genotype'].lower()
            if m['gene']=='WT':assert 'c57' in g or 'wt' in g or 'control' in g or 'wild' in g,(r,m)
            else:assert m['gene'].lower() in g,(r,m)
    write(o/'map.csv',[dict(field=field,key=k,sample=s,**meta[s]) for k,s in mapping.items()])
    dump(o/'identity.json',dict(at=stamp(),field=field,source=source,unmatched=sorted(set(meta)-set(mapping.values())),mapped=len(mapping),sample_table=len(rows),hash=digest(o/'map.csv')))
    sys.exit()
genes=(o/'features.txt').read_text(encoding='utf8').splitlines()
panel='Ash1l Bckdk Cul3 Hnrnpu Kdm6b Kmt5b Ptchd1 Setd5 Trip12 Usp7 Wac'.split()
exclude=[x for x in genes if x.lower() in {g.lower() for g in panel}]
assert len(exclude)>=8 and len(set(genes))==len(genes)
mask=np.array([x not in exclude for x in genes])
data=defaultdict(dict);num={}
for j in [1,2]:
    if not (o/f'units{j}.csv').exists():continue
    units=read(o/f'units{j}.csv');raw=np.memmap(o/f'counts{j}.bin',mode='r',dtype='<f8').reshape(len(units),len(genes))
    for r,x in zip(units,raw):
        group=r['population'];sample=r['sample'];n=int(r['n'])
        assert sample in meta and sample not in data[group]
        if group!='ALL' and n<20:continue
        assert x.sum()>0 and x.min()>=0
        data[group][sample]=np.log1p(x*(1e4/x.sum()))[mask]
        num[group,sample]=n
print('samples',len(data['ALL']),'genes',len(genes),'masked',exclude,flush=True)
def mean(seq):return np.mean(list(seq),axis=0)
def contrast(s,pool):
    m=meta[s]
    if m['gene']=='WT':return None
    same=[i for i in pool if meta[i]['lib']==m['lib']]
    a=[i for i in same if meta[i]['gene'] not in ('WT',m['gene'])]
    b=[i for i in same if meta[i]['gene']=='WT']
    c=[i for i in b if meta[i]['sex']==m['sex']]
    return [a,b,c] if a and c else None
def coeff(s,refs,index):
    w=np.zeros((3,len(index)))
    for j,L in enumerate(refs):
        w[j,index[s]]=1
        for i in L:w[j,index[i]]=-1/len(L)
    return w
def eligible(pool):return {i:ref for i in pool if (ref:=contrast(i,pool))}
def unit_mean(terms):
    bylib=defaultdict(list)
    for i,a in terms.items():bylib[meta[i]['lib']].append(a)
    return mean(mean(v) for v in bylib.values())
plans=[];pred=[];groups={};axes=[];support=[];roles=[];keys=list('ABC')
for group,md in data.items():
    units=list(md);idx={s:j for j,s in enumerate(units)}
    ev=eligible(units);libs={meta[s]['lib'] for s in ev}
    support.append(dict(population=group,samples=len(units),eligible=len(ev),libraries=len(libs),targets=len({meta[s]['gene'] for s in ev})))
    if len(libs)<2:continue
    X=np.stack(list(md.values()));groups[group]=(X,idx)
    for s,ref in ev.items():
        m=meta[s];lib=m['lib'];g=m['gene']
        for split in ['library_target','library']:
            train=[i for i in units if meta[i]['lib']!=lib and (split=='library' or meta[i]['gene']!=g)]
            tr=eligible(train)
            for method in (['shared'] if split=='library_target' else ['shared','same_target']):
                use={i:L for i,L in tr.items() if method=='shared' or meta[i]['gene']==g}
                trw=unit_mean({i:coeff(i,L,idx) for i,L in use.items()}) if use else np.zeros((3,len(idx)))
                ids=sorted({q for i,L in use.items() for q in [i]+sum(L,[])})
                assert set(ids).issubset(train) and all(meta[i]['lib']!=lib and (split=='library' or meta[i]['gene']!=g) for i in ids)
                assert set(ids).isdisjoint({s,*sum(ref,[])})
                assert all(not trw[:,idx[i]].any() for i in units if i not in ids)
                # The template below reads only the listed training profiles.
                y=trw[:,[idx[i] for i in ids]]@np.stack([md[i] for i in ids]) if use else np.zeros((3,mask.sum()))
                info=dict(population=group,split=split,method=method,sample=s,target=g,sex=m['sex'],library=lib,nuclei=num[group,s],training=len(use),fallback=int(not use),train_samples='|'.join(ids))
                for j,k in enumerate(keys):
                    plans.append(dict(**info,reference=k,controls='|'.join(ref[j]),n_ref=len(ref[j])))
                    pred.append(y[j]);axes.append((trw[j],coeff(s,ref,idx)[j]))
assert plans
write(o/'membership.csv',plans)
np.save(o/'sealed.npy',np.stack(pred),allow_pickle=False)
receipt=dict(time=stamp(),predictions=digest(o/'sealed.npy'),membership=digest(o/'membership.csv'),identity=digest(o/'map.csv'),protocol=digest(P/'protocol.md'),code=digest(Path(__file__)),genes=len(genes),excluded=exclude,remaining=int(mask.sum()),rows=len(pred))
dump(o/'seal.json',receipt)
assert receipt['predictions']==digest(o/'sealed.npy')
pred=np.load(o/'sealed.npy',mmap_mode='r',allow_pickle=False)
assert receipt['membership']==digest(o/'membership.csv')
scores=[];pools=defaultdict(list);max_error=0
gram={k:X@X.T/X.shape[1] for k,(X,idx) in groups.items()}
for r,y,(w,h) in zip(plans,pred,axes):
    group=r['population'];md=data[group];refs=r['controls'].split('|');s=r['sample']
    z=md[s]-mean(md[i] for i in refs)
    e=float(np.mean((z-y)**2));e0=float(np.mean(z**2))
    K=gram[group]
    max_error=max(max_error,abs((h-w)@K@(h-w)-e),abs(h@K@h-e0))
    norm=float(np.linalg.norm(y)*np.linalg.norm(z))
    row=dict(**r,zero=e0,model=e,cosine=float(z@y/norm) if norm else '',response_norm=float(np.linalg.norm(z)),predicted_norm=float(np.linalg.norm(y)))
    scores.append(row);pools[group,r['split'],r['method'],r['reference'],r['library']].append(row)
assert max_error<1e-10
write(o/'losses.csv',scores);write(o/'support.csv',support)
def agg(rs):
    a=float(mean(r['zero'] for r in rs));b=float(mean(r['model'] for r in rs))
    return dict(zero=a,model=b,gain_pct=(1-b/a)*100 if a>0 else None)
libraries=[];index=defaultdict(list)
for (pop,split,meth,ref,lib),rs in pools.items():
    a=dict(population=pop,split=split,method=meth,reference=ref,library=lib,n=len(rs),fallbacks=sum(x['fallback'] for x in rs),**agg(rs))
    libraries.append(a);index[pop,split,meth,ref].append(a)
write(o/'by_library.csv',libraries)
summ=[];changes=defaultdict(dict)
for (pop,split,meth,ref),rs in index.items():
    for omit in ['ALL']+sorted(r['library'] for r in rs):
        subset=[r for r in rs if r['library']!=omit]
        a=dict(population=pop,split=split,method=meth,reference=ref,omit=omit,libraries=len(subset),n=sum(r['n'] for r in subset),fallbacks=sum(r['fallbacks'] for r in subset),**agg(subset))
        summ.append(a);changes[pop,split,meth,omit][ref]=a['gain_pct']
write(o/'scores.csv',summ)
contrasts=[dict(population=p,split=s,method=m,omit=omit,**d,C_minus_A_pp=d['C']-d['A'],C_minus_B_pp=d['C']-d['B']) for (p,s,m,omit),d in changes.items() if None not in d.values()]
write(o/'changes.csv',contrasts)
whole=[r for r in summ if r['population']=='ALL' and r['omit']=='ALL' and r['split']=='library_target']
audit=dict(age=age,stamp=stamp(),measured_genes=len(genes),masked=exclude,scored_genes=int(mask.sum()),sample_counts=support[0],nuclei=sum(n for (p,s),n in num.items() if p=='ALL'),max_gram_error=float(max_error),rows=len(scores),seconds=time.monotonic()-t,seal=digest(o/'seal.json'),losses=digest(o/'losses.csv'),primary=whole,repeatability='Shared reference animals induce dependence. Omission ranges describe sensitivity only.')
dump(o/'audit.json',audit)
print(json.dumps(audit,indent=2))

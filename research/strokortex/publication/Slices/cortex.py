"""Execute in the folder containing protocol.md with Python 3.11+."""
import hashlib, itertools, json, platform, sys, scipy
from scipy.sparse import csr_matrix
import numpy as np,pandas as pd,h5py
from pathlib import Path
if not __debug__: raise ValueError("Use default Python mode")
def digest(p):
    with open(p,"rb") as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert digest('protocol.md')=='c25978d22ef6597d74afd3ff2cd09c2c31ea092a1ab66b7d07cd82dd3afa92f9'
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path('H:/Dataset/Strokortex_public_Ding/GSE284197_slice.h5ad')
assert digest(p)=='fc1871b4e8ef6cf501f01289569fcb5eb27a7b5127faa68c863db9349049aaa8'
f=h5py.File(p,'r')
def cat(k):
    g=f['obs'][k]
    return pd.Categorical.from_codes(g['codes'][:],categories=g['categories'].asstr()[:]).astype(object)
m=pd.DataFrame({k:cat(k) for k in ('individual','batch_name','timepoint','Gene_target','class','perturbation')})
m.columns=['d','b','t','g','c','a']
panel=['ARX','NEUROD2','NR2E1','SOX2','ZNF219']
nt='non-targeting'
assert m.notna().all().all() and m.d.nunique()==4 and all(m.groupby('d').t.nunique()==1)
assert (m.g.eq(nt)==m.a.eq('NT')).all()
assert pd.Index(f['obs']['_index'].asstr()[:]).is_unique
z=f['X']
genes=pd.Index(f['var']['_index'].asstr()[:])
assert genes.is_unique and set(panel)<=set(genes)
keep=(~genes.isin(panel))&(~genes.str.startswith('MT-'))
x=csr_matrix((z['data'][:],z['indices'][:],z['indptr'][:]),shape=z.attrs['shape'])
assert np.isfinite(x.data).all() and x.data.min()>=0 and (x.data==np.floor(x.data)).all()
f.close()
m.groupby(['d','b','t','c','g','a']).size().rename('n').to_csv('source_labels.csv')
m=m.loc[(m.c!='Technical')&(m.g.isin(panel+[nt]))].copy()
x=x[m.index][:,keep].astype(float)
depth=np.asarray(x.sum(1)).ravel()
x=x[depth>0]
m=m.loc[depth>0].reset_index(drop=True)
m['u']=np.floor(np.log2(depth[depth>0])).astype(int)
x.data=np.log1p(x.data*np.repeat(10000/depth[depth>0],np.diff(x.indptr)))
meta=dict(sha256=digest(p),source='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284197',python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__,h5py=h5py.__version__,protocol=digest('protocol.md'),code=digest('cortex.py'),all_genes=len(genes),retained_genes=x.shape[1],post_label_filter=len(depth),positive=len(m),target_cells=int(sum(m.g!=nt)),nt_cells=int(sum(m.g==nt)),donors=sorted(set(m.d)),classes=sorted(set(m.c)),panel=panel)
Path('metadata.json').write_text(json.dumps(meta,indent=2))
print(meta,flush=True)
def contrasts(depthmatch):
    rows={};weights=[];ledger=[]
    for (d,c),r in m.groupby(['d','c']):
      for g in panel:
        counts=np.zeros(3,int)
        w=np.zeros((3,len(m)));a=0
        for key,s in r.groupby(['b','u'] if depthmatch else ['b']):
            ids=[s.index[s.g==g],s.index[s.g==nt],s.index[~s.g.isin([g,nt])]]
            n=np.array([len(v) for v in ids])
            if n.min()==0:continue
            h=n.min() if depthmatch else n[0]
            counts+=n;a+=h
            for q,v in enumerate(ids):w[q,v]=h/len(v)
        ledger.append(dict(depthmatch=depthmatch,d=d,c=c,g=g,focal=counts[0],nt=counts[1],other=counts[2],weight=a,minimum=min(counts.min(),a)))
        if a>0:
            rows[d,c,g]=len(weights)
            weights.extend([(w[0]-w[1])/a,(w[0]-w[2])/a])
    w=np.array(weights)
    assert np.max(np.abs(w.sum(1)))<1e-10
    r=(csr_matrix(w)@x).toarray()
    return pd.DataFrame(ledger),{k:r[v:v+2] for k,v in rows.items()}

def ranking(l):
    d=l[:,None]-l[None,:]
    tol=1e-12
    best=l<=l.min()+tol
    return np.column_stack([(np.sum(d < -tol,axis=1)+.5*(np.sum(abs(d)<=tol,axis=1)-1))/(len(l)-1),best/best.sum(),best*(best.sum()==1)])
def mse(a,b):return np.mean((a-b)**2,axis=-1)
def gain(v,b):return 100*(1-v/b)
def gains(s):
    return dict(shared_vs_zero=gain(s.shared,s.zero),target_vs_zero=gain(s.same,s.zero),shared_vs_target=gain(s.shared,s.same),class_shared_vs_zero=gain(s.mu_shared,s.mu_zero))
query=[];distances=[];ledgers=[];idcal=[]
for dep in [False,True]:
    led,vec=contrasts(dep)
    ledgers.append(led)
    runs=[('depth',8,None)] if dep else [('primary',8,None),('all_supported',1,None),('D14',8,'GW19#240719-F')]+[('omit_'+d,8,d) for d in sorted(set(m.d))]
    for run,k,omit in runs:
        q=led.loc[(led.minimum>=k)&(led.d!=omit)]
        q=q.loc[q.groupby(['d','c']).g.transform('size')>=3]
        for j,ref in enumerate(['NT','Other']):
            means={(d,c):np.mean([vec[d,c,g][j] for g in h.g],0) for (d,c),h in q.groupby(['d','c'])}
            zero=np.zeros(x.shape[1])
            for (d,c),h in q.groupby(['d','c']):
                train=sorted([b for b,kc in means if b!=d and kc==c])
                assert d not in train and omit not in train
                sh=np.mean([means[b,c] for b in train],0) if len(train)>=2 else zero
                support=[[b for b in train if ((q.d==b)&(q.c==c)&(q.g==g)).any()] for g in panel]
                sa=np.stack([np.mean([vec[b,c,g][j] for b in D],0) if len(D)>=2 else zero for D,g in zip(support,panel)])
                for r in h.itertuples():
                    g=r.g;y=vec[d,c,g][j];i=panel.index(g);losses=mse(y,sa);v=ranking(losses)
                    ident=dict(run=run,ref=ref,donor=d,cell_class=c,target=g)
                    query.append(dict(**ident,n_focal=r.focal,n_nt=r.nt,n_other=r.other,n_train=len(train),n_train_same=len(support[i]),min_templates=min(map(len,support)),training='|'.join(train),same_train='|'.join(support[i]),zero=mse(y,zero),shared=mse(y,sh),same=losses[i],mu_shared=mse(means[d,c],sh),mu_zero=mse(means[d,c],zero),pairwise=v[i,0],top1=v[i,1],strict=v[i,2],shared_pairwise=.5,shared_top1=.2,shared_strict=0.))
                    for a,label in enumerate(panel):
                        distances.append(dict(**ident,candidate=label,n_train_label=len(support[a]),mse=losses[a],shared=mse(y,sh),pairwise=v[a,0],top1=v[a,1],strict=v[a,2]))
                    if run=='primary' and ref=='NT':
                        assert min(map(len,support))>=2
                        idcal.append((d,c,i,v))
xs=pd.DataFrame(query)
xs.to_csv('query.csv',index=False)
pd.DataFrame(distances).to_csv('template_losses.csv',index=False)
pd.concat(ledgers).to_csv('support.csv',index=False)
keys=['run','ref','donor']
cols='zero shared same mu_shared mu_zero pairwise top1 strict shared_pairwise shared_top1 shared_strict'.split()
cl=xs.groupby(keys+['cell_class'])[cols].mean()
don=cl.groupby(keys).mean()
group=don.groupby(['run','ref']).mean()
for r,n in [(cl,'class'),(don,'donor'),(group,'summary')]:
    z=r.assign(**gains(r))
    z=z.join(xs.groupby(r.index.names).size().rename('queries'))
    z=z.join(xs.groupby(r.index.names).min_templates.min().rename('min_templates'))
    z.to_csv(n+'.csv')
    if n!='class':print(z.loc['primary'].round(6).to_string())
ps=np.array(list(itertools.permutations(range(5))))
w=xs[(xs.run=='primary')&(xs.ref=='NT')]
assert len(w)==len(idcal)
def weight(d,c):
    return 1/w.donor.nunique()/w[w.donor==d].cell_class.nunique()/sum((w.donor==d)&(w.cell_class==c))
s=sum(weight(d,c)*v[ps[:,i],:2] for d,c,i,v in idcal)
assert np.max(abs(s[0]-group.loc[('primary','NT'),['pairwise','top1']]))<1e-12
pval=(s>=s[0]-1e-12).mean(axis=0)
p_adj=np.minimum(1,np.maximum(2*min(pval),pval))
perm=pd.DataFrame(s,columns=['pairwise','top1']);perm['indices']=[''.join(map(str,p)) for p in ps]
perm.to_csv('permutations.csv',index=False)
stat=pd.DataFrame(dict(metric=['pairwise','fractional_top1'],obs=s[0],nullmean=s.mean(0),p=pval,holm=p_adj))
stat.to_csv('identification.csv',index=False)
print(stat.to_string())

"""Independently rebuild all expression contrasts and losses. Primary NT template diagnostics."""
from pathlib import Path
import hashlib,json,sys,itertools
import numpy as np,pandas as pd,h5py
from scipy.sparse import csr_matrix
if not __debug__:raise ValueError("Use default Python mode")
meta=json.loads(Path('metadata.json').read_text())
source=Path(sys.argv[1]) if len(sys.argv)>1 else Path('H:/Dataset/Strokortex_public_Ding/GSE284197_slice.h5ad')
with source.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==meta['sha256']
with h5py.File(source) as f:
    def read(k):
        g=f['obs'][k]
        assert np.all(g['codes'][:]>=0)
        return g['categories'].asstr()[:][g['codes'][:]]
    obs=pd.DataFrame({k:read(k) for k in ['individual','class','Gene_target','batch_name','timepoint']})
    obs.columns=['d','c','g','b','day']
    x=f['X'];raw=csr_matrix((x['data'][:],x['indices'][:],x['indptr'][:]),shape=x.attrs['shape'])
    genes=f['var']['_index'].asstr()[:]
panel=meta['panel'];N='non-targeting'
assert set(obs['day'])=={'D14','D12'}
print(obs.groupby(['d','day','b']).size())
obs=obs[(obs.c!='Technical')&~obs.g.str.contains(',')].copy()
assert set(obs.g)==set(panel+[N])
X=raw[obs.index][:,[k for k,g in enumerate(genes) if not (g in panel or g.startswith('MT-'))]].astype('float64')
del raw
depth=X@np.ones(X.shape[1])
assert min(depth)>0 and X.shape[1]==38588
X=X.multiply((10000/depth)[:,None]).tocsr().log1p()
obs=obs.reset_index(drop=True);obs['u']=np.floor(np.log2(depth))
D=pd.read_csv('template_losses.csv',float_precision='round_trip').set_index(['run','ref','donor','cell_class','target','candidate'])
Q=pd.read_csv('query.csv',float_precision='round_trip')
S=pd.read_csv('summary.csv',float_precision='round_trip').set_index(['run','ref'])
maxerr=0.;out=[];rows=0;count=0;eligible=set()
def rank(x):
    z=list(x);low=min(z);best=[i for i,v in enumerate(z) if v<=low+1.e-12]
    return np.array([[sum(0.5 if abs(v-u)<1.e-12 else float(u>v) for j,u in enumerate(z) if j!=i)/4,
                      int(i in best)/len(best), int([i]==best)] for i,v in enumerate(z)])
def cos(x,y):
    norm=np.linalg.norm(x)*np.linalg.norm(y)
    return np.dot(x,y)/norm if norm>1e-12 else 0.
def err(x,y):return float(np.square(x-y).sum()/len(y))
primarycells={};vectors=[];weights=[];support=[]
for dep in [False,True]:
    response={}
    for (don,cls),m in obs.groupby(['d','c']):
        banks=[]
        for _,h in m.groupby(['b','u'] if dep else ['b']):
            banks.append({t:(ix.index.to_numpy(),np.asarray(X[ix.index].sum(axis=0))[0]) for t,ix in h.groupby('g')})
        for t in panel:
            v=[];total=np.zeros(3);nc=0;ids=[set(),set(),set()]
            for bank in banks:
                if N not in bank or t not in bank:continue
                other=[q for q in bank if q not in (N,t)]
                if not other:continue
                aa,ab=bank[t];ba,bb=bank[N];ca=np.concatenate([bank[q][0] for q in other]);cb=sum(bank[q][1] for q in other)
                n=np.array([len(aa),len(ba),len(ca)]);w=n.min() if dep else n[0]
                assert set(aa).isdisjoint(ba) and set(aa).isdisjoint(ca)
                v.append(w*np.array([ab/n[0]-bb/n[1],ab/n[0]-cb/n[2]]));total+=n;nc+=w
                for s,a in zip(ids,[aa,ba,ca]):s.update(a)
            if nc:response[don,cls,t]=(sum(v)/nc,min(total.min(),nc),ids)
    for (run,ref),summary in S.iterrows():
        if (run=='depth')!=dep:continue
        omit={'D14':'GW19#240719-F'}.get(run,run.removeprefix('omit_'))
        keep={k:v[0][int(ref=='Other')] for k,v in response.items() if v[1]>=(1 if run=='all_supported' else 8) and k[0]!=omit}
        yy={k:y for k,y in keep.items() if sum(b[:2]==k[:2] for b in keep)>=3}
        qq=Q[(Q.run==run)&(Q.ref==ref)]
        assert len(yy)==len(qq)==summary.queries
        cen={(d,c):sum(w for (x,y,t),w in yy.items() if x==d and c==y)/sum(x==d and y==c for x,y,t in yy) for d,c,_ in yy}
        for r in qq.itertuples():
            d,c,t=r.donor,r.cell_class,r.target
            train=sorted(i for i,b in cen if b==c and i!=d)
            assert r.training=='|'.join(train) and d not in train
            y=yy[d,c,t];zero=np.zeros_like(y)
            mu=sum(cen[i,c] for i in train)/len(train) if len(train)>1 else zero
            dist=[];zm=[];cc=[];sp=[]
            for label in panel:
                pp=[yy[i,c,label] for i in train if (i,c,label) in yy]
                g=sum(pp)/len(pp) if len(pp)>1 else zero
                dis=err(g,y);dist.append(dis);zm.append(err(g,zero));cc.append(-cos(g-mu,y-mu));sp.append(len(pp))
                s=D.loc[run,ref,d,c,t,label]
                assert len(pp)==s.n_train_label
                maxerr=max(maxerr,abs(dis-s.mse),abs(err(mu,y)-s.shared))
                rows+=1
            idx=panel.index(t)
            v=np.array([err(y,zero),err(y,mu),dist[idx],err(cen[d,c],mu),err(cen[d,c],zero),*rank(dist)[idx]])
            old=[r.zero,r.shared,r.same,r.mu_shared,r.mu_zero,r.pairwise,r.top1,r.strict]
            maxerr=max(maxerr,float(max(abs(v-old))));count+=1
            if run=='primary' and ref=='NT':
                for s,a in zip(['treatment','NT','Other'],response[d,c,t][2]):
                    primarycells.setdefault(s,set()).update(a)
                ns=qq.loc[qq.donor==d];w=1./qq.donor.nunique()/ns.cell_class.nunique()/sum(ns.cell_class==c)
                for name,scores in zip(['measured','zero_query','centred_cosine'],[dist,zm,cc]):
                    rr=rank(scores)[idx]
                    out.append(dict(method=name,donor=d,cell_class=c,target=t,first='|'.join(np.array(panel)[np.array(scores)<=min(scores)+1.e-12]),strict=int(rr[2]),top1=rr[1],pairwise=rr[0],weight=w))
                vectors.append((idx,rank(dist)[:,:2]));weights.append(w);support.append(sp)
        wt=np.array([1./qq.donor.nunique()/qq.loc[qq.donor==r.donor].cell_class.nunique()/sum((qq.donor==r.donor)&(qq.cell_class==r.cell_class)) for r in qq.itertuples()])
        for var in ['zero','shared','same','mu_shared','mu_zero','pairwise','strict','top1']:
            maxerr=max(maxerr,abs(float(np.dot(wt,qq[var]))-summary[var]))
assert rows==len(D) and count==len(Q) and maxerr<1.e-12
T=pd.DataFrame(out);T.to_csv('diagnostic_queries.csv',index=False)
hits=[]
for k in [[],['donor'],['target'],['donor','target']]:
    for key,t in T.groupby(['method',*k]):
        row=dict(method=key[0],donor='Overall',target='Overall',queries=len(t),strict_hits=int(t.strict.sum()),fractional_hits=t.top1.sum(),pairwise=np.average(t.pairwise,weights=t.weight),top1=np.average(t.top1,weights=t.weight),weight=t.weight.sum())
        row.update(dict(zip(k,key[1:])));hits.append(row)
H=pd.DataFrame(hits);H.to_csv('diagnostic_hits.csv',index=False)
print(H[(H.target=='Overall')&(H.donor=='Overall')|((H.method=='measured')&(H.donor=='Overall'))].to_string(index=False))
marks=np.array(support);perm=[]
for p in itertools.permutations(range(5)):
    vals=sum(w*v[p[j]] for w,(j,v) in zip(weights,vectors))
    perm.append(dict(mapping=''.join(map(str,p)),match=bool(np.all(marks==marks[:,p])),pairwise=vals[0],top1=vals[1]))
P=pd.DataFrame(perm)
P.to_csv('diagnostic_perms.csv',index=False)
assert np.max(abs(P[['pairwise','top1']].values-pd.read_csv('permutations.csv')[['pairwise','top1']].values))<1e-12
PP=P[P.match][['pairwise','top1']]
admit={k:len(v) for k,v in primarycells.items()}
info=dict(templates=rows,queries=count,max_abs_error=float(maxerr),primary_unique_cells=admit,permutations_matching_exact_training_counts=len(PP),p_matched=((PP>=PP.iloc[0]-1e-12).mean()).to_dict())
Path('audit.json').write_text(json.dumps(info,indent=2));print(info)

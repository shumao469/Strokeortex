"""Recompute the frozen contrast products from a matching public file and the selected zero-based rows."""
import os,sys,gzip,csv,hashlib
for key in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from pathlib import Path
P=Path(__file__).resolve().parent
digests={'GSE186301':'9b25690ca2a207f38972bbf8d983adf7b472fcaca8988d334eeae45753a1ac9c','Parse10M':'6cc748c13121249e454d97b56a1091ecd57fe99945b4004221c7eff580839986'}
def check_source(name,f):
    with f.open('rb') as inp:assert hashlib.file_digest(inp,'sha256').hexdigest()==digests[name]
def selection(file):
    with gzip.open(P/file,'rt',newline='') as f:rows=list(csv.DictReader(f))
    idx=np.array([int(r['axis']) for r in rows])
    keys=[(r['donor'],r['label']) for r in rows]
    assert np.unique(idx).size==len(idx)
    return idx,keys
def micro(f):
    idx,keys=selection('microglia_rows.csv.gz')
    assert len(idx)==4608
    x=np.empty((19587,len(idx)),np.int32)
    with gzip.open(f,'rt') as stream:
        assert len(stream.readline().split('\t'))==20231
        for j,line in enumerate(stream):
            v=np.fromstring(line.partition('\t')[-1],sep='\t',dtype=np.int32)
            assert len(v)==20231
            x[j]=v[idx]
    assert j==19586 and x.min()>=0
    z=np.zeros((36,x.shape[0]),float);labels=[]
    for j in range(36):
        block=x[:,j*128:(j+1)*128].T.astype(float)
        assert len(set(keys[j*128:(j+1)*128]))==1 and np.all(block.sum(axis=1)>0)
        labels.append(keys[j*128]);z[j]=np.log1p(block*(1e4/block.sum(axis=1))[:,None]).mean(axis=0)
    return dict(zip(labels,z)),['reference'],['null_query']
def parse(f):
    import h5py
    idx,keys=selection('cd14_rows.csv.gz')
    assert len(idx)==115200 and np.all(np.diff(idx)>0)
    def cat(name):
        g=source['obs'][name]
        cats=g['categories'].asstr()[()]
        return cats[g['codes'][()][idx]]
    with h5py.File(f,'r') as source:
        assert all(cat('cell_type')=='CD14 Mono')
        donor=cat('donor');sample=cat('sample');well=cat('bc1_well')
        assert np.array_equal(donor,[x[0] for x in keys])
        for i,(d,k) in enumerate(keys):
            if k in {'H7','H8','H9','H10','H11','H12'}:assert well[i]==k and sample[i]==d+'_PBS'
            else:assert sample[i]==d+'_'+k
        x=source['X'];ptr=x['indptr'][()]
        values=x['data'];indices=x['indices']
        means={k:np.zeros(40352,np.float32) for k in set(keys)}
        for i,j in enumerate(idx):
            r=slice(ptr[j],ptr[j+1]);v=np.asarray(values[r],float)
            assert v.sum()>0 and np.isfinite(v).all() and np.all(v>=0) and np.all(v==np.rint(v))
            np.add.at(means[keys[i]],indices[r],np.log1p(v*(1e4/v.sum())).astype(np.float32))
            if i%10000==0:print(i,'of',len(idx),flush=True)
        return {k:(v/np.float32(100)).astype(float) for k,v in means.items()},['H7','H9','H11'],['H8','H10','H12']
def validate(name,profiles,refs,nulls):
    pack=np.load(P/(name+'.npz'),allow_pickle=False)
    ds=pack['donors'];ls=pack['labels']
    zero=np.array([np.mean([profiles[d,k] for k in refs],axis=0) for d in ds])
    n=np.array([[profiles[d,k] for k in nulls] for d in ds])-zero[:,None,:]
    y=np.array([[profiles[d,k] for k in ls] for d in ds])-zero[:,None,:]
    y=y.reshape(-1,y.shape[2]);h=y@y.T/y.shape[1]
    err=float(np.max(np.abs(h[np.tril_indices(len(h))]-pack['lower'])))
    assert err<1.e-10 and np.max(np.abs((n*n).mean(axis=(1,2))-pack['null']))<1.e-10
    print(name,'all stored contrast products validated. Maximum absolute difference',err)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    name=sys.argv[1];f=Path(sys.argv[2]);check_source(name,f)
    validate(name,*({'GSE186301':micro,'Parse10M':parse}[name](f)))

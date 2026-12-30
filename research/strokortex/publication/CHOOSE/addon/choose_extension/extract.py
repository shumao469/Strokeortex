"""Read one fixed XDR v2 dgCMatrix prefix with explicit assertions and preserve only authorized columns."""
from pathlib import Path
import numpy as np
import sys,os,hashlib,json,csv,struct,re
P=Path(__file__).resolve().parent
N=7396216258
CUT=2363072489
CHUNK=48*1024**2
RDS='CHOOSE_full_dataset_srt.rds'
def read(path,sep='\t'):
    with path.open('r',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
def digest(path,alg='sha256'):
    with path.open('rb') as f:return hashlib.file_digest(f,alg).hexdigest()
def layout(meta,buf):
    ptr=np.frombuffer(buf,offset=25,dtype='>i4',count=49755).astype('i4')
    assert ptr[0]==0 and ptr[-1]==196722331 and len(meta)==49754
    assert np.array_equal(np.diff(ptr),[int(s['nFeature_RNA']) for s in meta])
    assert buf[199096:199104]==b'Dimnames' and struct.unpack_from('>ii',buf,199072)==(33850,49754)
    def names(j):
        ty,n=struct.unpack_from('>ii',buf,j);assert ty==16
        a=[];j+=8
        for _ in range(n):
            ty,size=struct.unpack_from('>ii',buf,j);j+=8
            assert ty&0xff==9 and 0<size<=512
            a.append(buf[j:j+size].decode('utf8'));j+=size
        return a,j
    genes,j=names(199112)
    cells,k=names(j)
    assert cells==[x['cell'] for x in meta] and len(set(cells))==len(cells)
    assert len(genes)==len(set(genes))==33850
    assert k+25+786889427==789293841 and buf[k+16:k+17]==b'x'
    assert struct.unpack_from('>ii',buf,k+17)==(14,196722331)
    return ptr,genes
def prepare(D,source):
    if source.exists():
        assert source.stat().st_size==CUT
        return
    tmp=source.with_suffix('.tmp')
    need=CUT
    with tmp.open('wb') as out:
        for i in range(0,CUT,CHUNK):
            part=D/'parts'/('%010d'%i)
            assert part.stat().st_size==CHUNK
            with part.open('rb') as f:
                todo=min(need,CHUNK)
                while todo:
                    b=f.read(min(2097152,todo));assert b
                    out.write(b);todo-=len(b);need-=len(b)
    assert need==0 and tmp.stat().st_size==CUT
    os.replace(tmp,source)
def verify(D):
    src=D/RDS
    assert src.stat().st_size==N
    p=hashlib.sha256();m=hashlib.md5();rem=CUT
    with src.open('rb') as f:
        while b:=f.read(2**21):
            m.update(b)
            if rem:
                z=b[:rem];p.update(z);rem-=len(z)
    assert not rem and m.hexdigest()=='bff474c70ab5d387d23ca9ef3dab6ad3'
    return p.hexdigest()
def run(D):
    meta=[s for s in read(P/'metadata.tsv') if s['gRNA']!='NA']
    assert digest(P/'metadata.tsv','md5')=='2eb8095fe2266c08554638b46bd6de77'
    src=D/RDS
    if not src.exists():
        src=D/'RNA_prefix.bin';prepare(D,src)
    with src.open('rb') as f:
        assert hashlib.sha256(f.read(103)).hexdigest()=='cf386c8a0d6f21b9779e8a53a156089e9677c12c382618f88da22fb3796b6215'
        f.seek(786889427)
        v=f.read(789293841-786889427)
    assert hashlib.sha256(v[:350001]).hexdigest()=='afda3f4765c1ccbde93294017e600baf6c57d17e733c0960346166342983b6bb'
    assert hashlib.sha256(v[199096:]).hexdigest()=='25537d578d9c26c9cf52037284b88d7cdac687b8b154335cb0318d9abe1c55ab'
    ptr,genes=layout(meta,v)
    axis=np.memmap(src,mode='r',dtype='>i4',offset=103,shape=(int(ptr[-1]),))
    values=np.memmap(src,mode='r',dtype='>f8',offset=789293841,shape=(int(ptr[-1]),))
    lookup={x['library'] for x in read(P/'source_support.csv',',')}
    dest=D/'rna';dest.mkdir(exist_ok=True)
    (dest/'genes.txt').write_text('\n'.join(genes)+'\n',encoding='utf8')
    indices=[];sums=[];supports=[0]
    with (dest/'i.bin').open('wb') as fa,(dest/'x.bin').open('wb') as fb:
        for j,row in enumerate(meta):
            lo,hi=map(int,ptr[j:j+2])
            idx=axis[lo:hi].astype('<i4')
            x=values[lo:hi].astype('<f8')
            assert idx[0]>=0 and idx[-1]<len(genes) and (np.diff(idx)>0).all()
            assert np.isfinite(x).all() and (x>0).all() and np.array_equal(x,np.floor(x))
            assert x.sum()==float(row['nCount_RNA']) and len(x)==int(row['nFeature_RNA'])
            pool=re.findall(r'(?<!\d)\d{6}(?!\d)',row['library']);assert len(pool)==1
            if pool[0] in lookup:
                assert row['induced']=='TRUE' and row['gRNA']!='NA'
                indices.append(j+1);supports.append(len(x)+supports[-1])
                fa.write(idx.tobytes());fb.write(x.tobytes())
    assert len(indices)==33563
    np.asarray(supports,dtype='<i4').tofile(dest/'p.bin')
    (dest/'indices.txt').write_text('\n'.join(map(str,indices))+'\n')
    dig=hashlib.sha256()
    with src.open('rb') as f:
        n=CUT
        while n:
            b=f.read(min(2**21,n));assert b
            dig.update(b);n-=len(b)
    out=dict(barcodes_checked=len(meta),rows=len(genes),valid_columns=len(indices),output_nnz=supports[-1],
             source_prefix_sha256=dig.hexdigest(),nfeature_checked=len(meta),total_checked=len(meta),
             intermediate_files={k:digest(dest/k) for k in ['i.bin','x.bin','p.bin','genes.txt','indices.txt']})
    (P/'matrix_check.json').write_text(json.dumps(out,indent=2))
    return out
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    if sys.argv[1]=='headers':
        ptr,genes=layout([s for s in read(P/'metadata.tsv') if s['gRNA']!='NA'],(P/'preview_after_i.bin').read_bytes()[:199096]+(P/'preview_names.bin').read_bytes()[:2205318])
        print(len(ptr)-1,len(genes),int(ptr[-1]))
    elif sys.argv[1]=='read':print(run(Path(sys.argv[2])))
    elif sys.argv[1]=='full':
        sha=verify(Path(sys.argv[2]));assert sha==json.loads((P/'matrix_check.json').read_text())['source_prefix_sha256']
        print(sha)
    else:raise ValueError(sys.argv[1])

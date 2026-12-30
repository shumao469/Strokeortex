"""Bounded range downloader for the three compressed NCBI objects with CRC validation."""
from pathlib import Path
import os,time,requests,sys,concurrent.futures as cf,hashlib,json,gzip,datetime,psutil
P=Path(__file__).resolve().parent
D=Path(sys.argv[1]);D.mkdir(exist_ok=True,parents=True)
if sys.platform=='win32':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
def part(args):
    url,start,end,path,total=args
    for trial in range(18):
        n=start+(path.stat().st_size if path.exists() else 0)
        if n==end:return
        try:
            with requests.get(url,headers={'Range':f'bytes={n}-{end-1}','Accept-Encoding':'identity'},stream=True,timeout=(12,45)) as r:
                r.raise_for_status()
                assert r.status_code==206 and r.headers['Content-Range']==f'bytes {n}-{end-1}/{total}'
                with path.open('ab',buffering=0) as f:
                    for b in r.raw.stream(256*1024,decode_content=False):
                        assert n+len(b)<=end
                        f.write(b);n+=len(b)
                if n!=end: raise IOError('short read')
                return
        except Exception as e:print(path,repr(e),flush=True);time.sleep(min(90,trial*6+3))
    raise IOError(str(path))
def one(k):
    N={'p14':690387426,'e14':597931656,'p4':622209835}[k]
    dst=D/f'GSE328363_cx_{k}_diet_seurat_RNA_assay.rds'
    u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE328nnn/GSE328363/suppl/'+dst.name
    prefix=dst.with_suffix('.part')
    a=prefix.stat().st_size if prefix.exists() else 0
    pieces=[(u,b,min(N,b+16777216),D/f'{k}_{b}.chunk',N) for b in range(a,N,16777216)]
    def count():return N if dst.exists() else a+sum(f.stat().st_size for _,_,_,f,_ in pieces if f.exists())
    base=count();t=time.monotonic()
    def status(state,**extra):
        n=count();s=time.monotonic()-t;speed=(n-base)/max(.001,s)
        data=dict(stage=state,bytes=n,total=N,seconds=round(s,1),eta_s=round((N-n)/speed) if speed>0 else None,source=u,pid=os.getpid(),at=datetime.datetime.now().astimezone().isoformat(),**extra)
        p=P/(k+'.tmp');p.write_text(json.dumps(data,indent=2))
        for _ in range(15):
            try:p.replace(P/(k+'.json'));return
            except PermissionError:time.sleep(.3)
    try:
        if not dst.exists():
            status('downloading')
            with cf.ThreadPoolExecutor({'p14':4,'p4':2,'e14':2}[k]) as pool:
                fs=[pool.submit(part,p) for p in pieces]
                while cf.wait(fs,timeout=5).not_done:status('downloading')
                for f in fs:f.result()
            status('validating');tmp=dst.with_suffix('.assembly')
            with tmp.open('wb') as out:
                for s in ([prefix] if a else [])+[piece[3] for piece in pieces]:
                    with s.open('rb') as f:
                        while buf:=f.read(2**20):out.write(buf)
            assert tmp.stat().st_size==N
            with gzip.open(tmp,'rb') as f:
                assert f.read(2)==b'X\n'
                while f.read(2**20):pass
            tmp.rename(dst)
        assert dst.stat().st_size==N
        with dst.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
        manifest=P/'source_hashes.json'
        if manifest.exists() and json.loads(manifest.read_text())[k]!=sha:
            raise ValueError('Source object differs from frozen release')
        status('downloaded',sha256=sha)
    except Exception as err:status('failed',error=repr(err));raise
with cf.ThreadPoolExecutor(3) as group:list(group.map(one,['p14','p4','e14']))

"""Run only the frozen GSE328363 ages, using a single low-priority R process."""
from pathlib import Path
import subprocess,time,psutil,os,sys,hashlib,json,datetime,csv,traceback
P=Path(__file__).resolve().parent
D=Path(sys.argv[1]).resolve()
if sys.platform=='win32':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
def wsl(p):
    if sys.platform!='win32':return str(p)
    return '/mnt/'+p.drive[0].lower()+p.as_posix()[2:]
def put(o,i,msg,**x):
    d=dict(at=datetime.datetime.now().astimezone().isoformat(),pid=os.getpid(),completed=i,total=4,message=msg,**x)
    tmp=o/'progress.tmp';tmp.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
    for _ in range(8):
        try:tmp.replace(o/'progress.json');return
        except PermissionError:time.sleep(.2)
def run(age,phase='inspect'):
    o=P/age;o.mkdir(exist_ok=True)
    src=D/f'GSE328363_cx_{age}_diet_seurat_RNA_assay.rds'
    t=time.monotonic()
    if phase=='inspect' and (o/'features.txt').exists():return
    put(o,1,'源对象校验与标签核查')
    with src.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==json.loads((P/(age+'.json')).read_text())['sha256']
    for file,digest in json.loads((P/'freeze.json').read_text())['sha256'].items():
        if file.startswith('../'):continue
        assert hashlib.sha256((P.parent/file).read_bytes()).hexdigest()==digest
    while psutil.virtual_memory().available<6*1024**3:put(o,1,'等待可用内存');time.sleep(20)
    def extract(mode):
        cmd=(['wsl.exe','-d','Ubuntu-22.04','--exec'] if sys.platform=='win32' else [])+['env','OPENBLAS_NUM_THREADS=1','OMP_NUM_THREADS=1','nice','-n','12','Rscript','--vanilla',wsl(P/'extract.R'),wsl(src),wsl(o)]
        if mode=='aggregate':cmd+=[wsl(o/'map.csv')]
        with (o/(mode+'.log')).open('wb') as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    if not (o/'features.txt').exists():extract('inspect')
    put(o,2,'已导出来源注释，核对标签',read_seconds=round(time.monotonic()-t,2))
    if phase=='inspect':return
    for stage in ['map','score']:
        with (o/(stage+'.log')).open('wb') as log:
            subprocess.run([sys.executable,'-I','-B','-X','utf8',str(P/'evaluate.py'),age,stage],stdout=log,stderr=subprocess.STDOUT,check=True)
        if stage=='map':
            extract('aggregate');put(o,3,'汇总完成，正在核查分折与损失')
    put(o,4,'已完成评分和独立损失复算',runtime_s=round(time.monotonic()-t,2))
phase=sys.argv[2]
waiting=list(sys.argv[3:]) or ['p14','p4','e14']
while waiting:
    for k in waiting.copy():
        try:state=json.loads((P/(k+'.json')).read_text())
        except (ValueError,FileNotFoundError):continue
        if state.get('stage')=='failed':raise RuntimeError(state)
        if state.get('stage')!='downloaded':continue
        try:run(k,phase)
        except Exception as exc:
            traceback.print_exc()
            put(P/k,1,'核对中，详见运行日志',error=str(exc)[:420])
        waiting.remove(k)
    if waiting:time.sleep(8)

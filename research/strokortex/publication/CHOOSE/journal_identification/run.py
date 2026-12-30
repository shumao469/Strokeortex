"""Run from Strokortex branch root. This requires the validated CHOOSE count prefix and existing scripts."""
from pathlib import Path
import os,sys,json,hashlib,datetime,subprocess,psutil,time
P=Path(__file__).resolve().parent
B=P.parent
D=B/'addon/choose_extension'
V=B/'addon/extended_verified'
H=Path('H:/Dataset/Strokortex_CHOOSE_7083558/extended/rna')
def read(path):return json.loads(path.read_text('utf8'))
def sha(f):
    with f.open('rb') as s:return hashlib.file_digest(s,'sha256').hexdigest()
def stamp():return datetime.datetime.now().astimezone().isoformat()
def wsl(f):return '/mnt/'+f.drive[0].lower()+f.as_posix()[2:]
def main():
    assert __debug__
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    m=read(D/'matrix_check.json');a=read(V/'source_receipt.json');z=read(D/'freeze.json')
    assert a['match'] and a['md5']==z['source_md5'] and a['prefix_sha256']==m['source_prefix_sha256']
    for n,v in z['hashes'].items():assert sha(D/n)==v
    for n,v in m['intermediate_files'].items():assert sha(H/n)==v
    assert read(B/'addon/extended_status.json')['stage']=='verified'
    files=[P/'protocol.md',P/'replay.R',P/'run.py',B/'addon/full_targets.R',D/'analyse.R',V/'source_receipt.json',V/'target_replay/target_draws.csv',V/'target_replay/coverage.csv',D/'matrix_check.json',D/'freeze.json']
    rec=dict(locked=stamp(),prior_forward_and_support_visible=True,assay=m['source_prefix_sha256'],files={f.relative_to(B).as_posix():sha(f) for f in files})
    f=P/'lock.json'
    if f.exists():assert read(f)['files']==rec['files']
    else:f.write_text(json.dumps(rec,indent=2))
    while psutil.virtual_memory().available<10*1024**3:time.sleep(12)
    args=['wsl.exe','-d','Ubuntu-22.04','--cd',wsl(B),'--','env','OPENBLAS_NUM_THREADS=1','OMP_NUM_THREADS=1','MKL_NUM_THREADS=1','R_MAX_VSIZE=12G','nice','-n','16','Rscript','--vanilla','journal_identification/replay.R',wsl(H),'journal_identification/'+sys.argv[1],'addon/choose_extension/complete']
    subprocess.run(args,cwd=B,check=True,creationflags=subprocess.CREATE_NO_WINDOW)
    print(stamp(),flush=True)
if __name__=='__main__':main()

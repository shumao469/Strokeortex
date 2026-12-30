from pathlib import Path
import sys,os,datetime,subprocess,hashlib,json,psutil,time
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P))
from run import read,sha,stamp,wsl,B,D,H
for f,h in read(P/'lock.json')['files'].items():assert sha(B/f)==h
m=read(D/'matrix_check.json')
for n,v in m['intermediate_files'].items():assert sha(H/n)==v
files=[P/'sensitivity.md',P/'sensitivity.R',P/'run_more.py',P/'results/randomization.csv',P/'results/audit.json']
f=P/'sensitivity_lock.json'
if not f.exists():f.write_text(json.dumps({'time':stamp(),'files':{x.relative_to(P).as_posix():sha(x) for x in files}},indent=2))
for k,v in read(f)['files'].items():assert sha(P/k)==v
while psutil.virtual_memory().available<10*1024**3:time.sleep(12)
args=['wsl.exe','-d','Ubuntu-22.04','--cd',wsl(B),'--','env','OPENBLAS_NUM_THREADS=1','OMP_NUM_THREADS=1','MKL_NUM_THREADS=1','R_MAX_VSIZE=12G','nice','-n','16','Rscript','--vanilla','journal_identification/sensitivity.R',wsl(H),'journal_identification/'+sys.argv[1],'addon/choose_extension/complete','journal_identification/matched']
subprocess.run(args,cwd=B,check=True,creationflags=subprocess.CREATE_NO_WINDOW)
print(stamp(),flush=True)

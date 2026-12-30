"""Recalculate identification with bundled distances or reconstruct the distances from licensed public CHOOSE data."""
from pathlib import Path
import zipfile,json,shutil,os,hashlib,subprocess,sys,argparse,csv
ROOT=Path(__file__).resolve().parent.parent
def calc_hash(f):
    with f.open('rb') as f0:return hashlib.file_digest(f0,'sha256').hexdigest()
def verify(src):
    for name,checksum in json.loads((src/'SHA256.json').read_text()).items():
        assert calc_hash(src/name)==checksum,name
def run():
    parser=argparse.ArgumentParser()
    parser.add_argument('destination',type=Path,help='Fresh directory outside this package')
    parser.add_argument('--source',type=Path,help='Folder containing the full CHOOSE_full_dataset_srt.rds and metadata.tsv from 8074791')
    args=parser.parse_args()
    dest=args.destination.resolve()
    assert __debug__ and not dest.exists() and ROOT not in dest.parents
    verify(ROOT)
    shutil.copytree(ROOT,dest)
    d=dest/'journal_identification';a=dest/'addon/choose_extension'
    ident='journal_identification/'
    python=[sys.executable,'-I','-B','-X','utf8']
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',LC_ALL='C.UTF-8')
    def call(args,path=dest):
        subprocess.run(args,cwd=path,check=True,env=env)
    if args.source:
        assert sys.platform!='win32','Run source reconstruction in Linux or WSL with R. Distance replay also supports Windows.'
        data=args.source.resolve()
        assert not (data/'rna').exists(),'Please use a fresh source folder for this replay.'
        shutil.copyfile(data/'metadata.tsv',a/'metadata.tsv')
        assert calc_hash(a/'metadata.tsv')==json.loads((a/'freeze.json').read_text())['hashes']['metadata.tsv']
        call(python+['extract.py','read',str(data)],a)
        call(python+['extract.py','full',str(data)],a)
        assert calc_hash(a/'matrix_check.json')==calc_hash(ROOT/'addon/choose_extension/matrix_check.json')
        call(['Rscript','--vanilla',ident+'replay.R',str(data/'rna'),ident+'matched','addon/choose_extension/complete'])
        call(['Rscript','--vanilla',ident+'sensitivity.R',str(data/'rna'),ident+'control','addon/choose_extension/complete',ident+'matched'])
    else:
        (d/'cached').rename(d/'matched')
        (d/'cached_control').rename(d/'control')
    call(python+[ident+'score.py','matched','results'])
    call(python+[ident+'check.py'])
    call(python+[ident+'audit_support.py','control','diagnostic'])
    import pandas as pd
    for folder in ('results','diagnostic'):
        for f in (d/'expected'/folder).glob('*.csv'):
            x=pd.read_csv(f)
            y=pd.read_csv(d/folder/f.name)
            pd.testing.assert_frame_equal(x,y,check_exact=False,rtol=1e-9,atol=1e-10)
    print('Published count checks, scoring and all reference summary tables agree.')
if __name__=='__main__':run()

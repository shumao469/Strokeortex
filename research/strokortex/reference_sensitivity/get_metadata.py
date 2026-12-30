"""Retrieve the public data dictionaries. Only the pinned versions are eligible."""
import json,hashlib,requests
from pathlib import Path
P=Path(__file__).resolve().parent
s=P/'screen'
def get(url,file,sha):
    if not file.exists():
        r=requests.get(url,timeout=90)
        r.raise_for_status()
        if hashlib.sha256(r.content).hexdigest()!=sha:
            raise RuntimeError(f"Source changed. Inspect {url} before using a new release.")
        file.write_bytes(r.content)
    assert hashlib.sha256(file.read_bytes()).hexdigest()==sha
a=json.loads((s/'klf/freeze.json').read_text())
get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE343291&targ=gsm&form=text&view=quick',s/'GSE343291_design.txt',a['design_sha256'])
b=json.loads((P/'mouse/freeze.json').read_text())
for name in ['GSE328363_sample_list.xlsx','GSE328363_feature_README.txt']:
    get('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE328nnn/GSE328363/suppl/'+name,s/name,b['sha256']['screen/'+name])
print('Three public metadata files match the frozen input hashes.')

"""Offline arithmetic and content integrity checks for the published replay directory."""
import csv,subprocess,sys,json,hashlib
from pathlib import Path
root=Path(__file__).resolve().parent
def rows(s):
    with (root/s).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def get(s):return json.loads((root/s).read_text(encoding='utf8'))
if (root/'checksums.json').is_file():
    for name,expected in get('checksums.json').items():
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==expected,name
a=[r for r in rows('cortex/run/controlled_summary.csv') if r['training']==r['evaluation'] and r['scheme']=='batch']
for r in a:assert abs((1-float(r['model'])/float(r['zero']))*100-float(r['gain_pct']))<1e-10
by={r['training']:float(r['gain_pct']) for r in a}
assert len(a)==7 and abs(by['joint']-by['random']+57.491157557)<1e-6
closed=rows('recognition/complete/observed.csv')
q=[r for r in closed if r['mouse']=='ALL' and r['method']=='centroid' and r['alpha']=='0.05' and r['mode']=='open']
assert [(int(r['n']),int(r['accepts'])) for r in q if r['role']=='unknown']==[(460,34)]
assert [(int(r['n']),int(r['correct_accepts'])) for r in q if r['role']=='known']==[(453,1)]
assert get('recognition/complete/verification.json')['rank_vectors']==5544
assert get('screen/klf/check.json')['loss_rows']==1902
for p in sorted((root/'mouse').glob('*/audit.json')):
    d=get(p)
    assert d['max_gram_error']<1e-10
    for r in d['primary']:
        assert abs((1-r['model']/r['zero'])*100-r['gain_pct'])<1e-10
    print(p.parent.name,d['nuclei'],d['rows'])
print('Checked cortical losses, cross-mouse retrieval denominators and scoring receipts.')

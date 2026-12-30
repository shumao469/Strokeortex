"""Independent verification of folds, repeated measurements and decision counts."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,gzip,json,hashlib,sys,math,time
if not __debug__:raise RuntimeError('Assertions required')
p=Path(sys.argv[1])
start=time.perf_counter()
audit=json.loads((p/'audit.json').read_text())
def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert all(digest(p/k)==v for k,v in audit['files'].items())
with (p/'../../sample_map.csv').open(encoding='utf8') as f:meta={r['col']:r for r in csv.DictReader(f)}
groups=defaultdict(Counter)
covered=defaultdict(set)
exposures=defaultdict(set)
with gzip.open(p/'decisions.csv.gz','rt',encoding='utf8') as f:
    for r in csv.DictReader(f):
        ctrl={r[k] for k in ('train_reference','calibration','eval_reference','negative')}
        assert len(ctrl)==4 and all(c.startswith('Scr') for c in ctrl)
        train=set(r['training'].split('|'))
        assert len(train)==int(r['n_candidates'])*3
        assert not ctrl&train and r['query'] not in train
        assert (r['query']==r['negative'])==(r['role']=='negative')
        assert (r['dictionary']==r['arm'])==(r['role']=='unknown')
        assert all(x[:-1].rstrip('_')!=r['dictionary'] for x in train)
        assert r['top1'] in {x[:-1].rstrip('_') for x in train}
        accepted=float(r['max_score'])>float(r['cutoff'])
        assert accepted==(int(r['size'])>0)
        assert int(r['hit'])==(r['arm']==r['top1'])
        same=meta[r['eval_reference']]['batch']==meta[r['query']]['batch']
        assert int(r['same_batch'])==same
        for mode in ('all','evaluation_batch_match') if same else ('all',):
            key=tuple(r[k] for k in ('panel','axis','rule','dictionary','role'))+(mode,)
            groups[key].update(n=1,accepted=int(accepted),hit=int(r['hit']),ok=int(accepted)*int(r['hit']),size=int(r['size']))
            covered[key].add(r['query'])
            exposures[key].add((r['allocation'],r['fold']))
with (p/'summary.csv').open(encoding='utf8') as f:
    rows=list(csv.DictReader(f))
    assert len(groups)==len(rows)
    for r in rows:
        key=tuple(r[k] for k in ('panel','axis','rule','dictionary','role','support'))
        c=groups[key]
        assert c['n']==int(r['decisions']) and len(covered[key])==int(r['unique_queries'])
        assert c['accepted']/c['n']==float(r['acceptance']) and c['size']/c['n']==float(r['mean_set_size'])
        if r['role']=='known':
            assert c['ok']/c['n']==float(r['correct_accepted']) and c['hit']/c['n']==float(r['top1'])
        if r['support']=='all':
            assert len(exposures[key])==24*(64 if r['panel']=='mCherry' else 16)
            if r['role']=='negative':assert len(covered[key])==4
res=dict(observed_groups=len(rows),seconds=time.perf_counter()-start,verifier_sha256=digest(Path(__file__)),
         audit_sha256=digest(p/'audit.json'),all_checks_passed=True)
(p/'verification.json').write_text(json.dumps(res,indent=2),encoding='utf8')
print(res)

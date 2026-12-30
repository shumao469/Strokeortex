"""Obtain and verify the 66 pinned public author tables.

With --source-dir, read paths from a local checkout of the pinned upstream
repository. Without it, use the pinned raw GitHub URLs.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import io
import json
import time
import requests

P=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--source-dir',type=Path,help='local checkout of the upstream author repository')
parser.add_argument('--target',help='optional single target for checking connectivity')
args=parser.parse_args()
blob=(P/'frozen_protocol.json').read_bytes().replace(b'\r\n',b'\n')
assert hashlib.sha256(blob).hexdigest()==(P/'frozen_protocol.sha256').read_text('utf8').strip()
plan=json.loads(blob)
checks=json.loads((P/'group_validation.json').read_text('utf8'))
lookup={(x['target'],x['condition']):x for x in checks}
expected=json.loads((P/'output'/'summary.json').read_text('utf8'))['input_hashes']
assert len(lookup)==66 and len(expected)==66
if args.target and args.target not in plan['paired_target_files']:
 raise ValueError('target is not in the frozen list')
out=P/'data'
out.mkdir(exist_ok=True)
session=requests.Session()
for target,pair in plan['paired_target_files'].items():
 if args.target and target!=args.target: continue
 for cond in ('noRT','RT'):
  name=target+'_'+cond+'.tsv'
  dst=out/name
  if dst.exists():
   if hashlib.sha256(dst.read_bytes()).hexdigest()!=expected[name]:
    raise RuntimeError('Existing extracted file differs from recorded hash: '+str(dst))
   print('verified cached',name,flush=True)
   continue
  rel=pair[cond]
  if args.source_dir:
   raw=(args.source_dir/rel).read_bytes()
  else:
   for attempt in range(6):
    try:
     r=session.get(plan['raw_url']+rel,timeout=(15,180))
     r.raise_for_status()
     raw=r.content
     break
    except requests.RequestException:
     if attempt==5: raise
     time.sleep(min(2**attempt,30))
  git_hash=hashlib.sha1(('blob '+str(len(raw))+'\0').encode('ascii')+raw).hexdigest()
  if args.source_dir and git_hash!=lookup[target,cond]['sha']:
   # A Windows checkout may convert a text blob's LF line endings to CRLF.
   # Accept the canonical form only when it matches the pinned Git blob.
   canonical=raw.replace(b'\r\n',b'\n')
   candidate=hashlib.sha1(('blob '+str(len(canonical))+'\0').encode('ascii')+canonical).hexdigest()
   if candidate==lookup[target,cond]['sha']:
    raw=canonical
    git_hash=candidate
  if git_hash!=lookup[target,cond]['sha']:
   raise RuntimeError('Upstream Git blob hash mismatch for '+rel)
  reader=csv.reader(io.StringIO(raw.decode('utf8')),delimiter=' ',quotechar='"',skipinitialspace=True)
  header=next(reader)
  if header!=['feature','ave_expr','log_fc','stat','pvalue','padj','rate1','rate2','group1','group2']:
   raise ValueError('Unexpected author table header for '+rel)
  records=[]
  for row in reader:
   if not row: continue
   if len(row)!=11 or row[-2:]!=[target+'_'+cond,'non-targeting_'+cond]:
    raise ValueError('Unexpected condition or record in '+rel)
   records.append(row[1]+'\t'+row[3])
  result=('# source_git_blob_sha\t'+git_hash+'\ngene\tlog_fc\n'+'\n'.join(records)+'\n').encode('utf8')
  if hashlib.sha256(result).hexdigest()!=expected[name]:
   raise RuntimeError('Extracted data mismatch for '+rel)
  temp=out/(name+'.partial')
  temp.write_bytes(result)
  temp.replace(dst)
  print('downloaded and verified',name,len(records),'genes',flush=True)
print('Input acquisition complete. Run python analyse.py, then python verify.py and python plot.py.')


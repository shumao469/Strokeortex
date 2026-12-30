import csv,hashlib,json,math,time
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
start=time.perf_counter()
f=(P/'frozen_protocol.json').read_bytes().replace(b'\r\n',b'\n')
assert hashlib.sha256(f).hexdigest()==(P/'frozen_protocol.sha256').read_text('utf8').strip()
plan=json.loads(f)
targets=sorted(plan['paired_target_files'])
assert len(targets)==33
checks=json.loads((P/'group_validation.json').read_text('utf8'))
lookup={(x['target'],x['condition']):x for x in checks}
assert len(lookup)==66
values={}
hashes={}
for target in targets:
 for cond in ('noRT','RT'):
  path=P/'data'/f'{target}_{cond}.tsv'
  raw=path.read_bytes();hashes[path.name]=hashlib.sha256(raw).hexdigest()
  lines=raw.decode('utf8').splitlines();assert lines[0].startswith('# source_git_blob_sha\t') and lines[1]=='gene\tlog_fc'
  assert lookup[target,cond]['sha']==lines[0].split('\t')[1]
  assert lookup[target,cond]['group1']==f'{target}_{cond}' and lookup[target,cond]['group2']==f'non-targeting_{cond}'
  d={}
  for row in csv.reader(lines[2:],delimiter='\t'):
   assert len(row)==2 and row[0] not in d
   try:val=float(row[1])
   except ValueError:val=float('nan')
   d[row[0]]=val
  values[target,cond]=d
shared=set.intersection(*(set(x) for x in values.values()))
shared-=set(plan['excluded_gene_symbols'])
genes=sorted(g for g in shared if all(math.isfinite(v[g]) for v in values.values()))
assert len(genes)>=5000,len(genes)
a=np.array([[values[t,'noRT'][g] for g in genes] for t in targets])
b=np.array([[values[t,'RT'][g] for g in genes] for t in targets])
def metric(x,y):
 denom=np.linalg.norm(x,axis=1)*np.linalg.norm(y,axis=1)
 assert np.all(denom>0)
 return np.sum(x*y,axis=1)/denom
def matrix(x,y):
 return (x/np.linalg.norm(x,axis=1,keepdims=True))@(y/np.linalg.norm(y,axis=1,keepdims=True)).T
raw=matrix(a,b)
centred=matrix(a-a.mean(axis=0),b-b.mean(axis=0))
observed={};null={};null_samples={}
seed=20261230
rng=np.random.default_rng(seed)
for name,m in [('raw',raw),('centred',centred)]:
 observed[name+'_mean_cosine']=float(np.diag(m).mean())
 observed[name+'_median_cosine']=float(np.median(np.diag(m)))
 observed[name+'_top1']=int(np.sum(np.argmax(m,axis=0)==np.arange(len(targets))))
rng=np.random.default_rng(seed)
perms=np.stack([rng.permutation(len(targets)) for _ in range(10000)])
for name,m in [('raw',raw),('centred',centred)]:
 avg=np.array([m[x,np.arange(len(targets))].mean() for x in perms])
 top=np.array([np.sum(np.argmax(m,axis=0)==x) for x in perms])
 null[name+'_mean_cosine']={'mean':float(avg.mean()),'q025':float(np.quantile(avg,.025)),'q975':float(np.quantile(avg,.975)),'p_one_sided':float((1+np.sum(avg>=observed[name+'_mean_cosine']))/(1+len(avg)))}
 null[name+'_top1']={'mean':float(top.mean()),'q025':float(np.quantile(top,.025)),'q975':float(np.quantile(top,.975)),'p_one_sided':float((1+np.sum(top>=observed[name+'_top1']))/(1+len(top)))}
 null_samples[name+'_mean_cosine']=avg
 null_samples[name+'_top1']=top
target_rows=[]
for i,t in enumerate(targets):
 target_rows.append({'target':t,'cosine_raw':raw[i,i],'cosine_centred':centred[i,i],'rank_raw':int(1+sum(raw[:,i]>raw[i,i])),'rank_centred':int(1+sum(centred[:,i]>centred[i,i]))})
out=P/'output';out.mkdir(exist_ok=True)
with (out/'permutation_scores.csv').open('w',encoding='utf8',newline='') as file:
 w=csv.writer(file);w.writerow(['permutation','raw_mean_cosine','centred_mean_cosine','raw_top1','centred_top1'])
 for i in range(len(perms)):w.writerow([i+1,null_samples['raw_mean_cosine'][i],null_samples['centred_mean_cosine'][i],null_samples['raw_top1'][i],null_samples['centred_top1'][i]])
with (out/'permutation_indices.csv').open('w',encoding='utf8',newline='') as file:
 w=csv.writer(file);w.writerow(['permutation']+targets)
 for i,row in enumerate(perms):w.writerow([i+1]+[targets[k] for k in row])
with (out/'target_scores.csv').open('w',encoding='utf8',newline='') as file:
 w=csv.DictWriter(file,fieldnames=target_rows[0].keys());w.writeheader();w.writerows(target_rows)
for name,m in [('raw',raw),('centred',centred)]:
 with (out/(name+'_cosine.csv')).open('w',encoding='utf8',newline='') as file:
  w=csv.writer(file);w.writerow(['reference_target']+targets)
  for target,row in zip(targets,m):w.writerow([target]+list(row))
summary={'status':'complete exploratory descriptive analysis','created':__import__('datetime').datetime.now().astimezone().isoformat(),'paired_targets':len(targets),'all_table_shared_finite_genes':len(genes),'features_exclude_target_symbols':True,'null_seed':seed,'replicates':10000,'results':observed,'randomisation':null,'runtime_seconds':time.perf_counter()-start,'permutation_interpretation':'target-label exchangeability; not a mouse-level inferential test','data_role':plan['study_role'],'input_hashes':hashes}
(out/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),'utf8')
(out/'genes.txt').write_text('\n'.join(genes)+'\n','utf8')
print(json.dumps({k:v for k,v in summary.items() if k!='input_hashes'},ensure_ascii=False,indent=2))

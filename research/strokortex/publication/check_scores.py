"""Run with Python 3.11 or later from an extracted copy. Uses the standard library."""
from collections import defaultdict
from pathlib import Path
from statistics import mean
import csv,math,json,hashlib
P=Path(__file__).resolve().parent
def get(f,**filters):
 with (P/f).open(encoding='utf-8-sig',newline='') as h:
  for r in csv.DictReader(h):
   if all(r[k]==str(v) for k,v in filters.items()):yield r
def group(L,*keys):
 g=defaultdict(list)
 for r in L:g[tuple(r[k] for k in keys)].append(r)
 return g
def avg(L,v,levels):
 if not levels:return mean(float(x[v]) for x in L)
 return mean(avg(z,v,levels[1:]) for z in group(L,levels[0]).values())
def isclose(x,y):assert abs(x-y)<1e-8,(x,y)
def gain(a,b):return 100*(1-a/b)
report=[]
def log(cohort,n,z,s,t,expected):
 isclose(gain(s,t),expected)
 print('%-24s %4d queries   zero %.8f    shared %.8f    direct %.8f    gain %+.4f%%'%(cohort,n,z,s,t,gain(s,t)))
 report.append([cohort,n,z,s,t,gain(s,t),gain(s,z),gain(t,z)])
m=list(get('Mouse/historical_units.csv',source='historical_absolute_batch'))
assert len(m)==12
log('Mouse cortical batches',135,*[avg(m,c,[]) for c in ['zero0','model1','model0']],3.183607696852564)
for bt,n,expected,top,pair in [(2,115,7.239902516394469,.31968419312169305,.6418549332611833),(1,397,2.9720967961457845,.17201140873015872,.6319100765306123)]:
 a=list(get('CHOOSE/addon/extended_verified/target_replay/target_draws.csv',level='class',batch=bt,arm='NTC_depth'))
 g=group(a,'method')
 assert len(g['shared',])==n*16
 axis=['pool','cl','target']
 log('CHOOSE held batch '+str(bt),n,avg(g['shared',],'zero',axis),avg(g['shared',],'model',axis),avg(g['same_target',],'model',axis),expected)
 q=list(get('CHOOSE/journal_identification/expected/results/query.csv',held_batch=bt,level='class',reference='NTC_depth',subset='supported',method='same_target'))
 assert len(q)==(52 if bt==2 else 69)
 isclose(avg(q,'top1',['pool','celltype']),top);isclose(avg(q,'pairwise',['pool','celltype']),pair)
x=list(get('Slices/query.csv',run='primary',ref='NT'))
assert len(x)==69 and len(group(x,'donor'))==4
assert all(r['donor'] not in (r['training']+'|'+r['same_train']).split('|') and int(r['min_templates'])>=2 for r in x)
ax=['donor','cell_class']
log('Human cortical slices',69,*[avg(x,k,ax) for k in ['zero','shared','same']],4.840092056586965)
isclose(avg(x,'top1',ax),.59375);isclose(avg(x,'pairwise',ax),.7953125)
assert sum(float(r['strict']) for r in x)==40
for lab,n,pct,acc in [('GSE186301',28,-72.781733544296,20/28),('Parse10M',1080,-38.79526341369151,585/1080)]:
 x=list(get('Stimulation/expected/per_donor.csv',source=lab))
 log(lab,n,*[avg(x,k,[]) for k in ['zero_mse','shared_mse','same_mse']],pct)
 isclose(avg(x,'top1_pct',[]),acc*100)
 assert sum(int(r['units']) for r in x)==n and all(float(r['shared_mse'])>float(r['same_mse']) for r in x)
print('All comparison and identification checks passed.')
if (P/'SHA256.txt').exists():
 for line in (P/'SHA256.txt').read_text().splitlines():
  digest,file=line.split('  ',1)
  assert hashlib.sha256((P/file).read_bytes()).hexdigest()==digest,file
 print('Source file digests passed.')

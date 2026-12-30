"""Recalculate the core StrokeTime contrasts with Python 3 standard library."""
from pathlib import Path
from collections import defaultdict
from statistics import mean,median
import csv,math
root=Path(__file__).resolve().parent
def rows(path):
    with (root/path).open(encoding='utf-8-sig',newline='') as fh:
        return list(csv.DictReader(fh))
def check(a,b):
    if not math.isclose(a,b,rel_tol=1e-8,abs_tol=1e-10):
        raise ValueError((a,b))
def gain(y,z):
    return 100*(1-y/z)
def weighted(items,field,keys):
    if not keys:
        return mean(float(r[field]) for r in items)
    groups=defaultdict(list)
    for record in items:
        groups[record[keys[0]]].append(record)
    return mean(weighted(group,field,keys[1:]) for group in groups.values())
raw=rows('cortex/03b_batch_per_unit.csv')
mapping={(v['scheme'],'batch'+v['heldout_batch']):v['group'] for v in rows('cortex/03c_batch_posthoc_centering.csv')}
for s in ['batch','prefix']:
    sub=[x for x in raw if x['definition']=='relative' and x['scheme']==s]
    assert len(sub)==135
    for row in sub:
        row['holdout_group']=mapping[(s,row['batch'])]
    assert len({row['holdout_group'] for row in sub})=={'batch':12,'prefix':10}[s]
    a,b=[weighted(sub,k,['holdout_group','batch']) for k in ['common','zero']]
    g=gain(a,b)
    src=next(x for x in rows('cortex/03d_batch_original.csv') if x['analysis']=='relative_'+s and x['method']=='common')
    check(g,float(src['gain_vs_zero_pct']))
    print('1',s,'pooled reduction',round(g,4))
data=rows('cortex/02g_cortex_held_panel.csv')
for name in sorted(set(x['support'] for x in data)):
    for h in ['batch','prefix']:
        z,y=[],[]
        for a in ['broad','matched']:
            x=next(r for r in data if r['support']==name and r['analysis']==a and r['holdout']==h)
            z.append(float(x['shared_zero_MSE']))
            y.append(float(x['shared_MSE']))
            check(gain(y[-1],z[-1]),float(x['shared_gain_vs_zero_pct']))
        print('2',name,h,'broad, matched, changes in zero and shared MSE (%):',*(round(t,4) for t in [gain(y[0],z[0]),gain(y[1],z[1]),gain(z[1],z[0]),gain(y[1],y[0])]))
gate=rows('atlas/01_gate12.csv')
values=[gain(float(x['candidate_MSE']),float(x['historical_MSE'])) for x in gate]
for x,v in zip(gate,values):
    check(float(x['gain_vs_historical_pct']),v)
print('3','historical comparisons meeting the 1% criterion',sum(x>=1 for x in values),'of',len(values))
amplitude=rows('atlas/amplitude_direction.csv')
for endpoint in sorted(set(r['endpoint'] for r in amplitude)):
    vals=[r for r in amplitude if r['endpoint']==endpoint and float(r['observed_rms'])>0]
    print('4',endpoint,len(vals),[round(median(float(r[k]) for r in vals),6) for k in ['amplitude_pct','cosine']])
for r in rows('atlas/05_paired_summary.csv'):
    if r['version']=='v10_paired':
        g=gain(float(r['candidate_MSE']),float(r['reference_MSE']))
        check(g,float(r['gain_pct']))
        print('5',r['endpoint'],round(g,6))
for r in rows('technical/Sensitivity.csv'):
    check(gain(float(r['descriptor_ridge']),float(r['zero'])),float(r['gain_vs_zero_pct']))
for r in rows('technical/series_macro.csv'):
    if r['reference']=='NTC1' and r['arm']=='descriptor_ridge':
        vals=[x for x in rows('technical/series.csv') if x['reference']=='NTC1' and x['metric']==r['metric']]
        g=gain(mean(float(x['descriptor_ridge']) for x in vals),mean(float(x['zero']) for x in vals))
        check(g,float(r['gain_pct']))
        print('S5',r['metric'],round(g,4))
cells=[x for x in rows('cd8/scores.csv') if x['task']=='A' and x['subset']=='fixed']
for arm in ['broad','matched']:
    r=next(x for x in cells if x['arm']==arm)
    print('CD8',arm,'MSE ratio',round(float(r['pred'])/float(r['zero']),5))

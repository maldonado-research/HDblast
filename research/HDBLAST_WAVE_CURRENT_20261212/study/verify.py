"""Validate the stored experiment or an independent replay. No network required."""
from collections import Counter
import csv
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
R=run_path(str(HERE/'replay.py'))
W=R['D']['W']
RAW=ROOT/'raw'


def need(ok,*what):
    if not ok: raise AssertionError(what)


def compare(x,y,path):
    if isinstance(x,dict):
        need(x.keys()==y.keys(),path)
        for k in x: compare(x[k],y[k],path+'/'+k)
    elif isinstance(x,list):
        need(len(x)==len(y),path)
        for i,(a,b) in enumerate(zip(x,y)): compare(a,b,path+'/'+str(i))
    elif isinstance(x,float):
        ab=3e-8 if '/diag/' in path or path.endswith(('/junction','/shift','/mu_shift')) else 1e-10
        if path.endswith(('/r','/cut_r','/crest_r','/end_r','/peak_gain')) or '/spectrum/' in path:
            ab=1e-72 if 'uncoupled' in path else 1e-62
        need(isclose(x,y,rel_tol=3e-6,abs_tol=ab),path,x,y)
    else: need(x==y,path,x,y)


def thermal_label(row):
    if row is None: return None
    need(row['valid_bias'] and row['max_bias']<=.1 and row['junction']<1e-7,'bath check')
    if row['screen']:
        need(row['events']['end']==5000 and row['H']>0 and row['share']>=.99 and
             row['logQ']>=W['P']['log'](W['P']['QMIN']) and 'turn' in row['events'],'endpoint')
    return row['outcome'],row['screen']


def validate(folder,export=False):
    for h in [ROOT/'plan.sha256',*HERE.glob('*.sha256'),ROOT/'base/SHA256SUMS']:
        for line in h.read_text().splitlines():
            digest,path=line.split('  ')
            need(sha256((h.parent/path).read_bytes()).hexdigest()==digest,path)
    names=[R['name'](j) for j in R['jobs']()]
    need(len(names)==len(set(names))==138,'grid length')
    data={}
    for name in names:
        fn=name+'.json'
        row=json.loads((folder/fn).read_text())
        if folder!=RAW: compare(json.loads((RAW/fn).read_text()),row,name)
        data[name]=row
    run_path(str(HERE/'split.py'))['check'](folder)
    for mix in (0,1):
        with np.load(folder/f'drive_{mix}.npz',allow_pickle=False) as a, np.load(
                HERE/f'drive_{mix}.npz',allow_pickle=False) as b:
            for k in b.files: np.testing.assert_allclose(a[k],b[k],rtol=1e-6,atol=1e-12)
            ref=data[f'primary-{mix}-16384']
            np.testing.assert_allclose([a['t_stop'],a['t_gate']],
                                       [ref['stop']['t'],ref['gate']['t']],rtol=0,atol=1e-10)
    records=[]
    err=0.
    checks=Counter()
    dt,late,tight=0.,0.,0.
    for name,row in data.items():
        if name.startswith('timing-'): continue
        mix,n=row['mix'],row['n']
        target=.5e-4*W['cold'][f'16384-{mix}-main']['cut']['u']**2
        stop=row['stop']
        need(target==row['target'] and row['pulse']['max_H']<0 and row['pulse']['gap']>0,name)
        need(isclose(sum(stop['spectrum']),stop['r'],rel_tol=1e-12),name)
        if row['gate']:
            need(isclose(row['gate']['r'],target,rel_tol=2e-6) and
                 row['gate']['t']<stop['t'] and row['gate']['r']>=row['gate']['required'],name)
        if n>=8192:
            residual=max(*row['pulse']['diag'].values(),*row.get('post_checks',{}).values(),
                         abs(stop['junction']),abs(row['end']['junction']))
            err=max(err,residual)
            need(residual<1e-4,name,residual)
            lower=data[name.rsplit('-',1)[0]+'-'+str(n//2)]
            for k in ('arrival','outcome','joint'):
                need(row.get(k)==lower.get(k),name,k)
            for k in ('gate','stop','end'):
                if row[k] is None: need(lower[k] is None,name,k)
                else: dt=max(dt,abs(row[k]['t']-lower[k]['t']))
            th=thermal_label(row.get('thermal'))
            need(th==thermal_label(lower.get('thermal')),name,'thermal')
            if th:
                for k,t in row['thermal']['events'].items():
                    late=max(late,abs(t-lower['thermal']['events'][k]))
            for key in ('thermal_fine','thermal_project'):
                if key in row: need(thermal_label(row[key])==th,name,key)
            if row['name'] in ('uncoupled','empty','opposite'):
                c=W['cold'][f'{n}-{mix}-main']['cut']
                for k in ('t','a','H','phi','u','mu'):
                    need(abs(stop[k]-c[k])<2e-11,name,k)
        drained=stop['spectrum'][-1] if 'nu' in row else None
        if n==8192:
            if 'nu' not in row:
                if row['gate']:
                    need(row['arrival']=='reverse',name)
                    checks['wave_target_then_reverse']+=1
                else:
                    need(row['outcome']=='crest',name)
                    checks['controls_crest_without_target']+=1
            elif row['seed']==1e-60:
                cut=row['arrival']=='cut'
                crest=row['outcome']=='crest'
                checks['drain_rows']+=1
                checks['drain_reached_cut']+=int(cut)
                checks['drain_target_at_cut']+=int(cut and drained>=target)
                checks['drain_crest']+=int(crest)
                checks['drain_joint']+=int(row['joint'])
                checks['drain_crest_and_bias_energy']+=int(cut and crest and drained>=stop['required'])
                need(row['joint']==(crest and cut and drained>=target),name)
                th=row['thermal']
                checks['assumed_plasma_tested']+=int(th is not None)
                checks['assumed_plasma_passed']+=int(th is not None and th['screen'])
        th=row.get('thermal') or {}
        records.append(dict(case=name,steps=n,pulse=mix,seed=row['seed'],K=row['K'],
            nu=row.get('nu',0),target=target,first_energy_time=(row['gate'] or {}).get('t'),
            arrival_stop=row['arrival'],t=stop['t'],phi=stop['phi'],u=stop['u'],H=stop['H'],
            wave=stop['spectrum'][0] if 'nu' in row else stop['r'],drained=drained,
            bias_minimum=stop['required'],continuous=row['outcome'],end_phi=row['end']['phi'],
            hypothetical_plasma=th.get('outcome'),plasma_size_pass=th.get('screen')))
    need(dt<2e-5,dt)
    need(checks==dict(wave_target_then_reverse=22,controls_crest_without_target=6,
         drain_rows=30,drain_reached_cut=20,drain_target_at_cut=8,drain_crest=8,drain_joint=0,
         drain_crest_and_bias_energy=4,assumed_plasma_tested=16,assumed_plasma_passed=14),checks)
    times=[]
    for mix in (0,1):
        fine=data[f'timing-{mix}-16384']
        other=data[f'timing-{mix}-8192']
        for group in ('grid','bisection','final_pair'):
            for x,y in zip(fine[group],other[group],strict=True):
                a,b=x['thermal'],y['thermal']
                need(thermal_label(a)==thermal_label(b) and x['crest']==y['crest'],'timing')
                if group=='final_pair': need(x['delay']==y['delay'],'pair')
                tight=max(tight,max(abs(v-b['events'][k]) for k,v in a['events'].items()))
                p=x['cut_to_switch']
                times.append(dict(pulse=mix,group=group,delay=x['delay'],u=p['u'],r=p['r'],
                    phi=p['phi'],crest=x['crest'],screen=a['screen'],outcome=a['outcome'],
                    turn_since_switch=a['events'].get('turn'),lnQ=a['logQ']))
    summary=dict(counts=dict(checks),full_output_files=len(data),max_arrival_or_climb_time_change=dt,
                 max_bath_event_change=late,max_timing_experiment_event_change=tight,
                 max_ledger_residual_at_8192_or_higher=err)
    if export:
        for fn,table in [('cases',records),('timing',times)]:
            with (HERE/(fn+'.csv')).open('w',newline='') as f:
                writer=csv.DictWriter(f,fieldnames=table[0].keys(),lineterminator='\n')
                writer.writeheader()
                writer.writerows(table)
        (HERE/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary


if __name__=='__main__':
    args=sys.argv[1:]
    folder=Path(args[0]).resolve() if args and args[0]!='--export' else RAW
    print(json.dumps(validate(folder,'--export' in args),indent=2))

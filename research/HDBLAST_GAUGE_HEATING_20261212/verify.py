"""Verify inputs, exclusions, cold cuts, trajectory summaries and alternative solvers."""
from collections import Counter
import json
from math import log, sqrt, pi, ceil, isclose
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
load = lambda program: run_path(str(HERE / (program+'.py')))
grid = load('grid')
plasma = grid['p']
ref = log(plasma['QMIN'])
groups = ('2048-{}-cut','4096-{}-cut','8192-{}-main','16384-{}-main',
          '16384-{}-fine','16384-{}-project','16384-{}-collocation')
names = [name.format(mix) for name in groups for mix in (0,1)]


def need(ok, label):
    if not ok:
        raise AssertionError(label)


def compare(x,y,label):
    if isinstance(x,dict):
        need(x.keys()==y.keys(), label)
        for k in x:
            compare(x[k],y[k],label+'/'+k)
    elif isinstance(x,list):
        need(len(x)==len(y),label)
        for i,(a,b) in enumerate(zip(x,y)):
            compare(a,b,label+'/'+str(i))
    elif type(x) is float:
        # Small residuals, tiny final energies and solver-mesh extrema vary by host.
        absolute = 3e-9 if label.endswith(('/junction','/shift')) else 2e-10
        if label.startswith(('summary/comparisons/','summary/direct_')):
            absolute = 2e-7
        if label.endswith(('/end_r','/cut_r','/crest_r')):
            absolute = 1e-15
        relative = .002 if label.endswith(('/T_max','/max_bias','/max_T_over_f','/exterior')) else 2e-6
        need(isclose(x,y,rel_tol=relative,abs_tol=absolute), (label,x,y))
    else:
        need(x==y,(label,x,y))


def summarize(db):
    need(set(db)==set(names),'incomplete set')
    for key,v in db.items():
        need(key==f"{v['n']}-{v['mix']}-{v['variant']}",'input label')
        c=v['cut']
        cap={2048:3.1e-5,4096:5.2e-6,8192:1.e-6,16384:2.2e-7}[v['n']]
        need(max(c['max_error'].values())<cap and c['radial_error']<2.4e-5,'cut error')
    weak, strong = load('weak'),load('ascent')
    for group in groups:
        cuts = [db[group.format(f)]['cut'] for f in (0,1)]
        weak['verify'](cuts)
        for f,cut in enumerate(cuts):
            strong['check_cut'](cut,f)
            need(cut['r']==cut['x']==0 and cut['status']=='closed' and
                 cut['min_gap']>0 and cut['final_power']==0 and cut['max_H']<0, 'pulse')
            need(db[group.format(f)]['window']['au_floor']>=.5, 'mode assumptions')
    vacuum = load('vacuum')
    vacuum['check']()
    need(vacuum['bound'](1e-4)['log10_density_floor']>0, 'vacuum exponent')
    need(ceil(log(2)*plasma['D']/(2*pi*.1*plasma['KAPPA']))==580690, 'amplification')
    fmin=sqrt(6)*plasma['M']*.0012/(2*pi)
    factor=plasma['KAPPA']*plasma['C']**3/(plasma['L']*fmin)**2
    need(6.417e-14<factor<6.418e-14 and factor*12480000**2<10, 'compactness')
    summary = dict(K_per_N_squared_limit=factor,cut_bounds=[],comparisons={})
    rows = []
    direct = []
    differences = {s:[] for s in ('8192-{}-main','16384-{}-fine','16384-{}-project')}
    for f in (0,1):
        primary = db[f'16384-{f}-main']
        summary['cut_bounds'].append(load('seed_bounds')['bounds'](primary['cut']))
        data = primary['rows']
        rows.extend(data)
        need([(r['delta'],r['K']) for r in data]==plasma['GRID'],'grid mismatch')
        for key,pairs in differences.items():
            compare_rows = db[key.format(f)]['rows']
            need(len(data)==len(compare_rows),'incomplete comparison')
            for a,b in zip(data, compare_rows):
                need(all(a[k]==b[k] for k in ('outcome','screen','K','delta')) and
                     a['events'].keys()==b['events'].keys(),('changed class',key,f,a,b))
                pairs.append((a,b))
        for r in db[f'16384-{f}-collocation']['rows']:
            a = data[plasma['GRID'].index((r['delta'],r['K']))]
            diff = []
            for event in ('turn','crest','reverse','lock'):
                need((r[event] is not None)==(event in a['events']), 'Radau event')
                if r[event] is not None:
                    diff.append(abs(r[event]-a['events'][event]))
            direct.append((max(diff),max(r['errors'].values())))
    for key,pairs in differences.items():
        diff=max(abs(a['events'][ev]-b['events'][ev]) for a,b in pairs for ev in a['events'])
        qdiff=max(abs(a['logQ']-b['logQ']) for a,b in pairs if a['logQ'] is not None)
        summary['comparisons'][key] = dict(time=diff,logQ=qdiff)
        need(max(diff,qdiff)<.001,(key,diff,qdiff))
    need(len(direct)==16,'missing Radau')
    summary['direct_time']=max(d[0] for d in direct)
    summary['direct_residual']=max(d[1] for d in direct)
    need(max(max(d) for d in direct)<1e-7,'direct verification')
    counts=Counter(r['outcome'] for r in rows)
    need(counts=={'end':59,'lock':21,'reverse':2},counts)
    ends=[r for r in rows if r['outcome']=='end']
    for r in ends:
        need(r['H']>0 and r['share']>=.99 and r['screen']==(r['logQ']>=ref),'endpoint')
        q=log(r['end_r'])/4+r['loga']
        need(abs(q-r['logQ'])<1e-12,'inconsistent Q')
    summary.update(outcomes=counts, passes=sum(r['screen'] for r in rows), logQ_min=ref,
                   min_share=min(r['share'] for r in ends),max_bulk=max(r['bulk_ratio'] for r in ends),
                   min_T=min(r['T_visible'] for r in ends), max_T=max(r['T_visible'] for r in ends),
                   max_bias=max(r['max_bias'] for r in rows),max_Tf=max(r['max_T_over_f'] for r in rows),
                   junction=max(r['junction'] for r in rows))
    need(summary['passes']==41 and summary['max_bias']<.1 and summary['max_Tf']<.001,'criteria')
    summary['scales']=[]
    for g,length,efficiency in [(106.75,50,1),(86.25,50,1),(86.25,50,.9),(86.25,10,1),(86.25,1,1)]:
        target = ref+log(106.75/g)/12+log(50/length)/2-log(efficiency)/4
        summary['scales'].append(dict(g=g,length=length,efficiency=efficiency,target=target,
                                      passes=sum(r['logQ']>=target for r in ends)))
    return summary


if __name__=='__main__':
    args=sys.argv[1:]
    if args[:1]==['collect']:
        folder=Path(args[1])
        db={key:json.loads((folder/(key+'.json')).read_text()) for key in names}
        doc=dict(summary=summarize(db),runs=db)
        (HERE/'results.json').write_text(json.dumps(doc,indent=1,sort_keys=True,allow_nan=False)+'\n')
    else:
        doc=json.loads((HERE/'results.json').read_text())
        db=doc['runs']
        for key in (names if args==['all'] else args):
            n,f,variant=key.split('-')
            new=grid['grid'](int(n),int(f),variant)
            compare(db[key],new,key)
            db[key]=new
        compare(doc['summary'],summarize(db),'summary')
    print(json.dumps(doc['summary'],indent=2,sort_keys=True))

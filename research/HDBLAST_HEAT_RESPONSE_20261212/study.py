"""Rebuild the rate grid with two projections of the pulse junction constraint."""
import argparse
import json
from pathlib import Path
import runpy
from concurrent.futures import ProcessPoolExecutor

HERE = Path(__file__).resolve().parent
driver = runpy.run_path(str(HERE/'pulse.py'))
evolve = runpy.run_path(str(HERE/'evolve.py'))['evolve']
independent = runpy.run_path(str(HERE/'replay.py'))['check']
rates = driver['RATES']
extra = (.75, .9, .95, 1.05)


def grid():
    for n in (2048,4096,8192,16384,32768):
        for f in (0,1):
            for rate in ((1.,) if n>8192 else rates if n==2048 else rates+extra):
                yield n,f,rate


def key(n,f,rate):
    return f"{n}-{f}-" + ('control' if rate is None else f'{rate:g}')


def summary(result):
    e = result['events']
    out = {name: row['t'] for name,row in e.items() if name!='cut'}
    out.update(outcome=result['outcome'],mu_correction=result['mu_correction'],
               max_error=max(result['errors'].values()),min_exterior=result['min_exterior'])
    if 'turn' in e:
        out['radius'] = e['turn']['a']
    if 'stop' in e:
        out['max_radius'] = e['stop']['a']
    if 'late' in e:
        late = e['late']
        out.update(loga=late['loga'],share=late['share'],Q=late['radiation']['a_r_quarter'])
    return out


def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False,sort_keys=True)+'\n')


def build(job):
    folder,(n,f,rate),reuse = job
    name = key(n,f,rate)
    raw = folder/'pulse'/(name+'.json')
    out = folder/'runs'/(name+'.json')
    if reuse and out.exists():
        return
    if not (reuse and raw.exists()):
        dump(raw,driver['run'](n,f,rate))
    row = json.loads(raw.read_text())
    t = row['tail']
    if (row['f'],row['rate'],t['steps'])!=(f,rate,n):
        raise ValueError(name)
    base = evolve(t,rate)
    row['adjust_mass'] = summary(base)
    if n>=8192:
        row['events'] = base['events']
        row['errors'] = base['errors']
    keep = evolve(t,rate,keep_mass=True)
    row['adjust_H'] = summary(keep)
    if n>=8192:
        alt = independent(t,rate,rtol=1e-11 if f==0 and rate==1 else 2e-10)
        row['second'] = alt
        last = keep['events'].get('late',keep['events'].get('lock'))
        dist = {k:abs(last[k]-alt[k]) for k in ('loga','H','x','m','r')}
        for k,k2 in [('turn','turn'),('stop','maximum'),('lock','lock')]:
            if (k in keep['events']) != (k2 in alt):
                raise ArithmeticError((name,alt))
            if k in keep['events']:
                dist[k] = abs(keep['events'][k]['t']-alt[k2])
        row['comparison'] = dist
    dump(out,row)
    print(name,row['adjust_mass']['outcome'],row['adjust_H']['outcome'],flush=True)


def assemble(folder,target):
    data = {key(*case):json.loads((folder/'runs'/(key(*case)+'.json')).read_text())
            for case in grid()}
    dump(target,data)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path,help='work directory')
    parser.add_argument('target',type=Path,help='output JSON file')
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--reuse',action='store_true',help='resume using your existing local work files')
    args=parser.parse_args()
    for part in ('pulse','runs'):
        (args.folder/part).mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(build,[(args.folder,case,args.reuse) for case in grid()]))
    assemble(args.folder,args.target)

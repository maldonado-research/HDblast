"""Rebuild one group of trajectories using a shared cold cut."""
from pathlib import Path
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
p = runpy.run_path(str(HERE/'plasma.py'))
launch = runpy.run_path(str(HERE/'launch.py'))['run']
window = runpy.run_path(str(HERE/'vacuum.py'))['window']
check = runpy.run_path(str(HERE/'checkthermal.py'))['check']


def grid(n,mix,variant='main'):
    tail = launch(n,mix,True)
    history = tail.pop('history')
    bounds = window(history)
    uniform = runpy.run_path(str(HERE/'uniform.py'))
    uniform['threshold']()
    uniform['check'](history)
    if variant == 'cut':
        rows = []
    elif variant == 'collocation':
        rows = [dict(delta=d,K=k,**check(tail,d,k)) for d,k in p['GRID']
                if (d==1e-4 and k in (100,500,650,1000,10000)) or
                (d==.01 and k==100000) or (d==1e-6 and k==650) or not d]
    elif variant in ('main','project','fine'):
        rows = [p['evolve'](tail,d,k,keep_mu=variant=='project',fine=variant=='fine')
                for d,k in p['GRID']]
    else:
        raise ValueError(variant)
    return dict(n=n,mix=mix,variant=variant,cut=tail,window=bounds,rows=rows)


if __name__=='__main__':
    n,mix,variant,out=sys.argv[1:]
    Path(out).write_text(json.dumps(grid(int(n),int(mix),variant),indent=2,
                                    allow_nan=False,sort_keys=True)+'\n')

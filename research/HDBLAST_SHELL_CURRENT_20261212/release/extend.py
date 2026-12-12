"""Longer endpoint sensitivity check after reading the original four-width run."""
from runpy import run_path
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json
import sys

ROOT=Path(__file__).resolve().parent
R=run_path(str(ROOT/'release.py'))
ref=json.loads((ROOT/'release.json').read_text())


def run(job):
    name,kw=job
    row=R['evolve'](**kw,end_at=6)
    if name in ref:
        prev=ref[name]
        R['compare'](prev['trace'],row['trace'][:len(prev['trace'])])
        R['compare'](prev['samples'],row['samples'][:len(prev['samples'])])
    R['need'](row['free_budget']<1e-7 and row['work_after_off']<1e-12,'energy conservation')
    R['need'](row['max_residual']<3e-7 and row['max_norm_error']<1e-11,'residual')
    print(name,row['zeroes'],row['lowest'],row['max_abs_a'],flush=True)
    return name,row


def jobs():
    for name,kw in R['variants']():
        if not name.endswith('-main'):continue
        yield name,kw
        yield name.replace('main','wider'),dict(kw,nk=832,nu=40,extra=5.,umax=3.)


if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        runs=dict(pool.map(run,jobs()))
    f=ROOT/'extend.json'
    if sys.argv[1:]==['--save']:
        f.write_text(json.dumps(runs,indent=2,allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        R['compare'](runs,json.loads(f.read_text()))
        print('All eight extended tests passed.')
    else:raise SystemExit('Usage: extend.py [--save]')

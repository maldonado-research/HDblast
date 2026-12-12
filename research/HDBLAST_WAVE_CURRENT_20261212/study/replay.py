"""Reproduce one or all Cloud 5 calculations in an independent output directory."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import os
from runpy import run_path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
D=run_path(str(HERE/'drain.py'))


def jobs():
    for n in (4096,8192,16384):
        for mix in (0,1):
            for kind in D['W']['CASES']:
                if n<16384 or kind in ('primary','3456','K10000'):
                    yield ('waves',kind,mix,n)
            for rate in D['RATES']:
                if n<16384 or rate in (290,320):
                    yield ('drain',rate,60,mix,n)
            if n<16384:
                for exponent in (50,70):
                    yield ('drain',290,exponent,mix,n)
            if n>4096:
                yield ('timing',mix,n)


def name(job):
    return '-'.join(map(str,job[1:] if job[0]=='waves' else job))


def solve(task):
    dest,job=task
    prefix=[sys.executable,'-I','-B',str(HERE/(job[0]+'.py'))]
    subprocess.run(prefix+list(map(str,job[1:]))+[str(dest)],check=True,stdout=subprocess.DEVNULL)
    return name(job)


if __name__=='__main__':
    dest=Path(sys.argv[1]).resolve()
    dest.mkdir(parents=True,exist_ok=False)
    tasks=[(dest,j) for j in jobs() if len(sys.argv)==2 or name(j) in sys.argv[2:]]
    if not tasks or (len(sys.argv)>2 and len(tasks)!=len(sys.argv)-2):
        raise ValueError('Unrecognized case')
    with ProcessPoolExecutor(int(os.getenv('WORKERS','3'))) as pool:
        for case in pool.map(solve,tasks):
            print(case,flush=True)

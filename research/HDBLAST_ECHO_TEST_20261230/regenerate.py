"""Replay stored metric profiles. Use python3 -IB regenerate.py PROFILES NEW_FOLDER."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import csv
import math
import subprocess
import sys

root=Path(__file__).resolve().parent


def configurations():
    yield 'pressure', 'pressure', []
    for name,opts in [('primal',[]),('cubic',['--degree','3']),('tighter',['--steps','6'])]:
        yield name,'primal',opts
    for name,opts in [('resolved',[]),('fit3',['--degree','3']),('repeat',['--steps','48']),
                      ('short',['--short'])]:
        yield name,'track',['--controls']+opts
    for case in ('centered','disabled','offset'):
        args=['--case',case]
        if case!='centered':
            args+=['--radii','4.125','4.5','4.625']
            yield case,'track',args+['--controls']
        yield case+'_massive','track',args+['--massive']
        small=['--case',case,'--radii','4.125','--controls']
        if case=='centered':
            yield 'centered_full','track',small
        for suffix,opts in [('fine',['--steps','60']),('half',['--end','.054']),
                            ('early',['--end','.036']),('short',['--short'])]:
            yield case+'_'+suffix,'track',small+opts


def replay(config):
    name,script,args=config
    local=out/(name+'.csv')
    with local.open('xb') as stream:
        subprocess.run([sys.executable,'-IB',root/(script+'.py'),profiles]+args,
                       stdout=stream,check=True)
    original=root/local.name
    exact=original.read_bytes()==local.read_bytes()
    if not exact:
        with local.open() as f, original.open() as g:
            for a,b in zip(csv.reader(f),csv.reader(g),strict=True):
                for x,y in zip(a,b,strict=True):
                    if x!=y:
                        assert math.isclose(float(x),float(y),rel_tol=1.e-8,abs_tol=1.e-12), (name,x,y)
    return name,exact


if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit(__doc__)
    profiles,out=map(Path,sys.argv[1:])
    out.mkdir(parents=True,exist_ok=False)
    total=identical=0
    with ThreadPoolExecutor(max_workers=3) as pool:
        for name,exact in pool.map(replay,configurations()):
            total+=1
            identical+=int(exact)
            print(name,'identical' if exact else 'within tolerance',flush=True)
    print(total,'tables checked,',identical,'identical')

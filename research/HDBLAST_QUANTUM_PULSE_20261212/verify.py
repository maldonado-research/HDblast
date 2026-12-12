"""Repeat each test from this directory with isolated Python subprocesses."""
from pathlib import Path
from hashlib import sha256
import os
import subprocess
import sys
from tempfile import TemporaryDirectory
import json
import math

ROOT=Path(__file__).resolve().parent

def run(*args):
    subprocess.run([sys.executable,'-I','-B',*args],cwd=ROOT,check=True,
                   env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))


def compare(a,b):
    if isinstance(a,dict):
        if a.keys()!=b.keys(): raise ValueError('field keys')
        for k in a: compare(a[k],b[k])
    elif isinstance(a,list):
        if len(a)!=len(b): raise ValueError('field count')
        for x,y in zip(a,b): compare(x,y)
    elif isinstance(a,float):
        if not math.isclose(a,b,rel_tol=2e-5,abs_tol=1e-11): raise ValueError((a,b))
    elif a!=b:
        raise ValueError((a,b))


def field():
    with TemporaryDirectory() as d:
        output=Path(d)/'repeat.json'
        run('field/field_check.py','base',str(output))
        compare(json.loads((ROOT/'field/field_check.json').read_text()),
                json.loads(output.read_text()))
        print('Compared all 60 field tests')


if __name__=='__main__':
    groups={'energy':[('bound.py',),('enclosure.py',),('unique.py',),('spectrum.py',),('dirac.py',)],
            'feedback':[('feedback.py',)],'history':[('prepare.py',),('window.py','base')],
            'field':[('prepare.py',)]}
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ')
        if sha256((ROOT/f).read_bytes()).hexdigest()!=h: raise ValueError(f)
    for group in sys.argv[1:] or groups:
        for task in groups[group]: run(*task)
        if group=='field': field()
        print('Verified',group,flush=True)

"""Replay both launch histories with source labels. Optionally refine and compare."""
import csv
from concurrent.futures import ThreadPoolExecutor
import math
from pathlib import Path
import subprocess
import sys
import tempfile

base=Path(__file__).resolve().parent
columns=('early','late','density','heat','work','energy')
target=1.0568242627433


def read(name):
    with (base/name).open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]


def build(folder,stem):
    exe=Path(folder)/stem
    subprocess.run(['g++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
                    '-Wall','-Wextra','-Werror',str(base/(stem+'.cpp')),'-o',str(exe)],check=True)
    return exe


def solve(exe,scale,d,ramp,mesh=(1000,12,96),last=.8,offset=0.):
    n,a,res=mesh
    if scale==0:
        a=1
    cmd=[exe,*map(str,(n,a,res,d,scale,last,ramp,offset))]
    data=subprocess.check_output(cmd,text=True)
    rows=[list(map(float,line.split())) for line in data.splitlines()]
    assert len(rows)==4 and all(len(r)==24 and all(map(math.isfinite,r)) for r in rows)
    u,v=rows[-2:]
    assert max(abs(r[17]) for r in rows)<2e-6
    assert abs(v[22]-v[12])<2e-7
    assert abs(v[7]/v[6]-1)<4e-6
    assert v[18]>.46 and v[19]>.98 and v[20]<5e-7 and v[21]<2e-9
    assert 0<v[15]<=v[16]<.71 and 0<v[11]<v[12]
    if scale==0:
        assert v[20]==0 and v[23]==0
    else:
        assert v[20]>0 and v[23]<.001
    return dict(zip((*columns,'z','mass','slow','fast'),
                    (u[6],v[6],v[8],v[12],v[11],v[13],v[14],v[10],v[15],v[16]),strict=True))


def agree(a,b,cols=columns):
    return max(abs(a[k]/b[k]-1) for k in cols)


def run_tables(exe,rows):
    def one(item):
        (scale,d,ramp),ref=item
        trial=solve(exe,scale,d,ramp)
        return agree(trial,ref,trial.keys() & ref.keys())
    with ThreadPoolExecutor(2) as pool:
        change=max(pool.map(one,rows.items()))
    print('Table replay, maximum fractional discrepancy',change,flush=True)
    assert change<3e-8
    cold=rows[0,0,0]
    assert abs(cold['late']/8.397885433352895e-7-1)<2e-8
    assert abs(rows[0,.00278787984464,0]['late']/cold['late']-target)<3e-8
    for ramp,lo,hi in ((0,.0035,.0036),(.1,.0036,.004)):
        ref=rows[5,0,ramp]
        a,b=rows[5,lo,ramp],rows[5,hi,ramp]
        assert a['late']/ref['late']+.00015<target<b['late']/ref['late']-.00015
        assert b['early']<a['early']<ref['early']
        assert ref['density']<a['density']<b['density']<cold['density']
        assert b['heat']<a['heat']<ref['heat']
        assert ref['energy']<a['energy']<b['energy']
        if ramp==0:
            assert a['late']/cold['late']+.00015<target<b['late']/cold['late']-.00015


def refine(exe,rows):
    trials=[(n,m) for n in (0.,.1) for m in [(500,12,96),(1000,6,96),(1000,12,48),
                                              (1000,24,96),(1600,16,160),None]]
    def comparison(item):
        r,mesh=item
        trial=solve(exe,5,.0036,r,mesh) if mesh else solve(exe,5,.0036,r,last=.75)
        return r,mesh,agree(trial,rows[5,.0036,r])
    with ThreadPoolExecutor(2) as pool:
        for r,mesh,error in pool.map(comparison,trials):
            print('Ramp, mesh or shortened source, maximum fractional change',r,mesh,error,flush=True)
            assert error<(2e-6 if mesh else 1e-10)


def cross(exe,rows):
    for ramp,amplitudes in [(0,(0,.0035,.0036)),(.1,(0,.0036,.004,.005))]:
        worst=0
        for d in amplitudes:
            cmd=[exe,'1800','8','480',str(d),'5']
            if ramp:
                cmd.append('ramp')
            r=list(map(float,subprocess.check_output(cmd,text=True).split()))
            assert len(r)==24 and all(map(math.isfinite,r))
            trial=dict(zip(columns[:5],(r[10],*r[15:19]),strict=True))
            worst=max(worst,agree(trial,rows[5,d,ramp],columns[:5]))
        print('Independent solver comparison, ramp and maximum fractional discrepancy',ramp,worst)
        assert worst<1e-6


if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--refine'],['--cross']):
        raise SystemExit('Use python3 -IB verify.py [--refine | --cross]')
    sharp=read('cases.csv')
    gradual=read('gradual.csv')
    rows={(x['scale'],x['delta'],0):x for x in sharp}
    rows.update({(5,x['delta'],.1):x for x in gradual})
    assert len(rows)==14
    with tempfile.TemporaryDirectory() as folder:
        if '--cross' in sys.argv:
            cross(build(folder,'retarded'),rows)
        elif '--refine' in sys.argv:
            refine(build(folder,'bands'),rows)
        else:
            run_tables(build(folder,'bands'),rows)
    print('Checks passed.')

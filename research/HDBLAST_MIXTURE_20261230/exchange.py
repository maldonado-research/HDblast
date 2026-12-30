"""One-face energy flux and two-face charge checks. Standard library."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
source = here.parent / 'HDBLAST_SUPPLY_20261230'


def read(name):
    with (source / name).open() as stream:
        return list(csv.DictReader(stream))


def event(row):
    R,rho,quantum,D,x,inc,ret,j,P = (F(row[k]) for k in
        'R rho rhoq reserve excess incoming returned j normal'.split())
    E = (inc+ret)/2-P
    A = E-P
    V = 20*(rho-quantum-D/(10000*R**4))-A-64*F('0.0055')**2*(1+x)
    p = E+P-V
    s,e = P-p,p+A
    assert s>0 and E==e+s and e>p>abs(j)>0
    assert abs((inc-ret)/4-j)<E/10**12
    # q_max^2=ep. The wave's two characteristic powers sum to (inc+ret)/4.
    q2 = e*p
    gross2 = 16*q2/(inc+ret)**2
    assert gross2<F('0.3697')**2
    # For a reflecting gas use X^2=s^2+j^2 for the stiff wall-frame density.
    X2 = s*s+j*j
    assert X2<P*P and X2<(s+F('0.007342')*E)**2
    vlim = F('0.07223')
    assert abs(j)*(1-vlim**2)<2*s*vlim
    X = sqrt(X2)
    return R,j,j*j/q2,gross2,abs(float(j))/(X+float(s)),float(j*j/E)/(X+float(s))


def analysis():
    groups = defaultdict(list)
    for row in read('stress.csv'):
        groups[row['run']].append(event(row))
    assert len(groups)==6 and sum(map(len,groups.values()))==5732
    assert sum(j<0 for values in groups.values() for _,j,*r in values)==5083
    phases = {}
    for row in read('current.csv'):
        flux = F(row['incoming'])-F(row['returned'])
        ratio = F(row['charge_flux'])/(10000*flux)
        key = row['run'],row['phase']
        assert key not in phases
        phases[key] = flux,ratio
    for key,values in groups.items():
        assert all(4<=r[0]<t[0]<=F(19,4) for r,t in zip(values,values[1:]))
        assert values[0][1]>0>values[-1][1]
        assert sum(a[1]*b[1]<0 for a,b in zip(values,values[1:]))==1
        returnSamples = [r for r in values if r[1]<0]
        R,j,z,*_ = max(returnSamples,key=lambda r:r[2])
        gain = (1+sqrt(z))/(1-sqrt(z))
        floor = {'mesh_disabled':'1.985','mesh_centered':'2.17008','mesh_offset':'1.858'}
        if key in floor:
            a = F(floor[key])
            assert z>((a-1)/(a+1))**2
        J0,Q0 = phases[key,'launch']
        J1,Q1 = phases[key,'release']
        assert J0>0>J1 and F('0.0444')<Q0<F('0.0492')<F('0.1941')<Q1<F('0.2153')
        yield dict(run=key,samples=len(values),returnSamples=len(returnSamples),
                   Rpeak=float(R),peakGainLower=gain,
                   maxGrossRatio=sqrt(max(r[3] for r in values)),
                   maxElasticSpeed=max(r[4] for r in values),
                   maxElasticCostFraction=max(r[5] for r in values),
                   launchNet=float(J0),releaseNet=float(J1),
                   launchChargeRatio=float(Q0),releaseChargeRatio=float(Q1))


if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--write']):
        raise SystemExit('python3 -IB exchange.py [--write]')
    rows = list(analysis())
    if sys.argv[1:]:
        with (here/'exchange.csv').open('w',newline='') as stream:
            writer = csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with (here/'exchange.csv').open() as stream:
        for r,t in zip(rows,csv.DictReader(stream),strict=True):
            assert r.keys()==t.keys() and r['run']==t['run']
            assert all(abs(v-float(t[k]))<1e-12 for k,v in r.items() if k!='run')
            print(r['run'],r['returnSamples'],r['peakGainLower'],r['maxElasticSpeed'])

"""Independent checks of the archived tables. Only the Python standard library is needed."""
from pathlib import Path
from math import exp, expm1, log1p, fsum, sqrt, isclose, isfinite, ceil
import csv

if not __debug__:
    raise SystemExit('Use assertions')


def read(name):
    with Path(__file__).with_name(name+'.csv').open() as f:
        data=list(csv.DictReader(f))
    for row in data:
        for key,value in row.items():
            if key not in ('method','source','label') and value:
                row[key]=float(value)
                assert isfinite(row[key])
    return data


def near(a,b):
    assert isclose(a,b,abs_tol=2.e-11,rel_tol=1.e-9),(a,b)


def thermal(n,b):
    return 1/expm1(n*b) if b*n<700 else 0.


def planck_energy(E):
    lo,hi=0.,4.
    for _ in range(70):
        b=(lo+hi)/2
        if fsum(n**3*thermal(n,b) for n in range(1,513))>E:
            lo=b
        else:
            hi=b
    return b


results=read('results')
profiles=read('histories')
replay=read('replay')
spec=read('spectra')
assert list(map(len,[results,profiles,replay,spec]))==[57,802,8,2048]
assert sum(row['modes']==0 for row in results)==22
assert sum(bool(row['F']) for row in results)==4
for row in results:
    for k,limit in dict(mass_error=.016,k_error=.00008,energy_error=4.e-6,
                        charge_error=1.9e-5,trace_error=.000051).items():
        assert 0<=row[k]<limit
    assert abs(row['rho']*row['R']**3+row['work']-row['in_energy']+row['back_energy'])<4.e-6
    if row['modes']:
        assert row['balance']<1.e-8
        assert abs(row['rhoq']*row['R']**3+row['qwork']-row['pump']+row['returned_pump'])<1.e-8
        near(row['instant_energy']*row['weight']*1.e-6,row['rhoq']*row['R']**4)
        if row['F']:
            assert all(row[k]=='' for k in ('energy','peak','count','inv_temp'))
        else:
            near(row['rhoq'],3*row['pq'])
            near(row['energy'],row['instant_energy'])

for s in 'AB':
    ref,=[r for r in results if r['source']==s and r['modes']==512]
    sub=[r for r in profiles if r['source']==s]
    assert len(sub)==401 and sub[0]['R']==2 and sub[0]['rhoq']==0
    assert ref['last_active']<3.23 and ref['balance']<8.1e-12
    for a,t in zip(sub,sub[1:]):
        assert t['R']>a['R'] and t['pump']>=a['pump'] and t['returned_pump']>=a['returned_pump']
        near(t['E']*1.e-4,t['rhoq']*t['R']**4)
        if t['R']>3.23:
            near(t['E'],ref['energy'])
            near(t['rhoq'],3*t['pq'])
    for label in ('coupled','classical'):
        check,=[r for r in replay if r['label']==label and r['source']==s and
                r['cells']==320 and r['method']=='inverse']
        assert check['energy_tail']<.0023 and check['step_error']<6.e-9
        if label=='coupled':
            assert check['replay_error']<3.e-7
        r=ref if label=='coupled' else check
        occ=[x for x in spec if x['label']==label and x['source']==s]
        assert [x['n'] for x in occ]==list(range(1,513))
        assert all(x['occupation']>=0 for x in occ)
        b=planck_energy(r['energy'])
        near(b,r['inv_temp'])
        for x in occ:
            near(x['planck'],thermal(x['n'],b))
        for key,count in [('occupation','count'),('planck','planck_count')]:
            near(fsum(x['n']**2*x[key] for x in occ),r[count])
            near(fsum(x['n']**3*x[key] for x in occ),r['energy'])
        var=fsum(2*x['n']**4*x['occupation']*(1+x['occupation']) for x in occ)
        zero=exp(-.5*fsum(x['n']**2*log1p(x['occupation']) for x in occ))
        near(sqrt(var)/r['energy'],r['relative_sd'])
        near(zero,r['vacuum_probability'])
        dist=.5*fsum(x['n']**3*abs(x['occupation']-x['planck']) for x in occ)/r['energy']
        floor=(r['planck_count']-r['count'])/(r['energy']*(1-1/512))
        assert 1>dist>floor>0
        print(s,label,'spectral distance, count floor, copies for <10% fractional SD',
              dist,floor,ceil(100*var/r['energy']**2))
        if label=='coupled':
            assert .43<r['count']/r['planck_count']<.45 and r['peak']==10
            assert 1.08<r['relative_sd']<1.09 and .15<zero<.16
        else:
            assert .72<1-ref['energy']/r['energy']<.73
    vals=[r['energy'] for r in results if r['label']=='coupled' and
          r['cells']==320 and r['source']==s and r['modes']==128 and r['weight']==100]
    assert len(vals)==2 and abs(vals[0]/vals[1]-1)<1.2e-6
print('Energy, pressure, cutoff, reversals, statistics and control trajectories passed')

# The closest energy redistribution with the same count empties the lowest levels first.
for s in 'AB':
    r,=[r for r in results if r['source']==s and r['modes']==512]
    target=(r['planck_count']-r['count'])/r['energy']
    moved=0.
    for n in range(1,512):
        remaining=target/(1/n-1/512)
        capacity=n**3*thermal(n,r['inv_temp'])/r['energy']
        if remaining<=capacity:
            moved+=remaining
            break
        moved+=capacity
        target-=capacity*(1/n-1/512)
    else:
        raise AssertionError('Infeasible count')
    assert n==4 and .3204<moved<.3206
    print(s,'sharp distance floor and partially depleted level',moved,n)

from math import asinh, sinh
def squeeze(s):
    return [asinh(sqrt(x['occupation'])) for x in spec if x['source']==s and x['label']=='coupled']
L=fsum(n*n*log1p(2*sinh((a-b)/2)**2)
       for n,(a,b) in enumerate(zip(squeeze('A'),squeeze('B'),strict=True),1))
upper=(1+sqrt(-expm1(-L)))/2
assert .5<upper<.50081
print('Single-copy equal-prior number-only classification ceiling',upper)
for s in 'AB':
    p=exp(-fsum(x['n']**2*log1p(x['planck']/(1+x['planck']))
                for x in spec if x['source']==s and x['label']=='coupled'))
    assert .00112<p<.00113
    print(s,'thermal probability of all even, equal-prior success',p,1-p/2)

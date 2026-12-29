"""Standard-library replay of the energy, response and consistency tests."""
from pathlib import Path
import math
import csv
root=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Keep assertions enabled")


def rows(name):
    with (root/(name+'.csv')).open() as f:
        data=list(csv.DictReader(f))
    return [{k: v if k in ('run','src','state') else float(v) for k,v in r.items()} for r in data]


def check(ok,tag):
    if not ok:
        raise ValueError(tag)


runs={r['run']:r for r in rows('runs')}
assert len(runs)==56
for name,r in runs.items():
    H,E=r['H'],r['E']
    check(abs(r['Wtrace']+r['Wr']-H)<2e-7,name)
    check(abs(r['inward']-r['outward']+r['pdv']-H/4)<7e-8,name)
    check(abs(r['forward']-r['back']-E)<1e-9 and 0<=E<=H,name)
    check(r['kdef']<1e-6 and r['workdef']<2e-10 and r['mdef']<.00013,name)
    check(r['hdef']<1.5e-7 and r['properdef']<7e-8 and r['edef']<1e-11,name)
    k=math.sqrt((1.125+r['rho4'])**2-1-1/16+r['m4']/256)
    check(abs(r['k4']-k)<1e-10,name)
    if r['b']==0:
        check(H==E==0,name)
        continue
    check(r['off']<3.05,name)
    if r['fixed']:
        check(r['net_trace']>0>r['pdv'] and r['Wr']==0,name)
    else:
        check(r['net_trace']<0<r['pdv'],name)
    if r['g']==0:
        check(E==0 and H>0,name)
    if r['g']==10:
        check(E>.99*H and r['back']>.16,name)
    if '_fine' in name or '_high' in name:
        ref=runs[name.replace('_fine','_base').replace('_high','_base')]
        check(all(abs(ref[k]-r[k])<8e-5 for k in ['E','H','net_trace','pdv']),name)

starts={r['run']:r for r in rows('start')}
assert len(starts)==32
modes=rows('modes')
controls=rows('forks')
bounds={r['run']:r for r in rows('transfer')}
noise={r['run']:r for r in rows('noise')}
probes=rows('probe')
assert len(modes)==9216 and len(controls)==256 and len(probes)==224
for name,start in starts.items():
    x,p,H,E,g=[start[k] for k in ('x','p','H','E','g')]
    assert abs(H-E-(x*x+p*p)/2)<1e-9
    assert abs(H-runs[name]['H'])<1e-9
    vals=[]
    for n,m in enumerate([m for m in modes if m['run']==name],1):
        assert n==m['n']
        z=complex(m['re'],m['im'])
        w=math.hypot(n,g*x)
        occ=abs((w-n)+(w+n)*z)**2/(4*n*w*(1-abs(z)**2))
        vals.append((n*n*w*occ,-n*n/2*math.log1p(occ)))
    assert len(vals)==start['M'] and abs(math.fsum(t[0] for t in vals)-E)<1.e-9
    check(abs(math.exp(math.fsum(t[1] for t in vals))-noise[name]['p0'])<1.e-9,name)
    a={r['state']:r for r in controls if r['run']==name}
    t=bounds[name]
    assert len(a)==8
    for state,r in a.items():
        assert abs(H-r['E4']-(r['x4']**2+r['p4']**2)/2)<1e-8
        if state in ('quiet','vacuum'):
            continue
        assert abs(r['E0']-E)<1e-9
        if state!='Gibbs':
            assert t['E4_lo']-1e-8<=r['E4']<=t['E4_hi']+1e-8
    for state,suffix in [('max','hi'),('min','lo')]:
        assert abs(a[state]['J0']-t['J_spectrum_'+suffix])<1e-8
    assert abs(a['original']['E4']-runs[name]['E'])<1e-7
    ps=[r for r in probes if r['run']==name]
    assert len(ps)==7
    if g==1:
        assert t['E4_lo']>4.26*E and t['E_ceiling']<.0152*H
    if g==6:
        assert all(r['fitted_E']>4.50>H for r in ps)
    if g==10:
        assert all(r['gibbs']>r['actual']>r['own_gibbs'] for r in ps)
        assert a['min']['E4']<.53*H and a['original']['E4']>.99*H
        assert noise[name]['final_p0']>.75 and noise[name]['final_above_share']==1

for r in rows('budget'):
    assert r['H']==starts[r['run']]['H']
    assert r['gap_milli']>=3745 and r['infidelity_ppb']>=5900
    for t in rows('spectrum'):
        if t['run']==r['run']:
            assert 1000*t['temple']>r['lower_milli']
            assert 1000*t['trial']<r['upper_milli']
print('56 shell ledgers, 32 release states, 256 branches, 224 detector settings and energy bounds verified')

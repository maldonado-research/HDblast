"""Re-evaluate the measured integrals, the launch slopes and both numerical budgets."""
from collections import defaultdict
import csv
from math import sqrt, isfinite
from pathlib import Path
import runpy

root=Path(__file__).resolve().parent


def table(name):
    with (root/name).open() as f:
        for raw in csv.DictReader(f):
            d={k:v if k in ('run','grid') else float(v) for k,v in raw.items()}
            assert all(isfinite(x) for x in d.values() if isinstance(x,float))
            yield d


def integrate(rows,clock,key,transform=lambda x:x):
    t=[r[clock] for r in rows]
    y=[transform(r[key]) for r in rows]
    assert all(a<b for a,b in zip(t,t[1:]))
    return sum((v-u)*(b+a)/2 for u,v,a,b in zip(t,t[1:],y,y[1:]))


def wave():
    traces=defaultdict(list)
    for row in table('signals.csv'):
        traces[row['run']].append(row)
    results={r['run']:r for r in table('waves.csv')}
    assert len(results)==len(traces)==9 and sum(r['nodes'] for r in results.values())==86697
    print('wave    full ratio    reduced ratio    allowable fractional integral error')
    for name,rows in traces.items():
        assert len(rows)==1033 and rows[0]['u']==rows[0]['tau']==0 and rows[-1]['u']==.516
        w=results[name]
        X=integrate(rows,'u','L',sqrt)
        Y=integrate(rows,'tau','W',sqrt)
        ratio=Y/X
        assert abs(X-w['X'])<2e-6 and abs(Y-w['Y'])<2e-6
        assert abs(w['ratio']-w['Y']/w['X'])<1e-12
        assert abs(w['ratio']-w['clock'])<2e-8
        assert .972<ratio<.974 and abs(ratio-w['ratio'])<2e-6
        assert 0<w['stored'] and abs(w['stored']-w['energy']+w['wallWork'])<1e-7
        assert all(rows[-1][k]==w[k] for k in ['s','y','m','R','tau'])
        threshold=(1-ratio)/(1+ratio)
        assert threshold>.013
        prices=sorted((sqrt(r['L']),.00025 if i in (0,len(rows)-1) else .0005) for i,r in enumerate(rows))
        delta=X-Y
        cost=0.
        for price,dt in prices:
            take=min(price*dt,delta)
            cost+=price*take
            delta-=take
        b=w['threshold']
        dual=b*(X-Y)-sum(x*max(0,b-x)*dt for x,dt in prices)
        assert delta==0 and 0<=cost-dual+1e-14<2e-6
        assert abs(cost-w['floor'])<3e-6 and .0058<cost<.0063
        assert .028<w['loss']<.030
        print(name,*(round(x,9) for x in [w['ratio'],ratio,threshold]))
    for drive in ('centered','offset','disabled'):
        q=[results[g+'_'+drive]['ratio'] for g in ('pilot','mesh','fine')]
        assert max(q)-min(q)<1e-5
    return results['fine_disabled']


def onset():
    groups=defaultdict(dict)
    for d in table('opening.csv'):
        t=d['u']
        groups[d['grid']][t]=d
        assert d['L']>0 and d['B']>0 and d['A']>0
    assert [len(groups[k]) for k in ('pilot','mesh','fine')]==[80,160,320]
    print('first-node overshoot and later estimates of delta')
    for grid,g in sorted(groups.items()):
        def slope(t):
            return (1-g[t]['A']/g[t]['L'])/t
        est=2*slope(.0005)-slope(.001)
        assert abs(est-2.2717441141)<.0003
        if grid=='fine':
            assert abs(2*slope(.00025)-slope(.0005)-2.2717441141)<.0002
            assert abs(g[.000125]['B']/g[.000125]['L']/.000125**2-2.276834705)<.0004
        assert 2.45<slope(min(g))<2.49
        t=min(g)
        delayed=2*slope(round(16*t,9))-slope(round(32*t,9))
        assert abs(delayed-2.2717441141)<.0005
        print(grid,slope(t),slope(.0005),slope(.001),est,delayed)


def dust(wave):
    launch=list(table('launch.csv'))
    assert len(launch)==4129 and all(r['L']>=0 and abs(r['w'])<=1 for r in launch)
    amount=integrate(launch,'u','L')
    charge=integrate(launch,'u','Q')
    assert abs(amount-wave['fresh'])<3e-8 and abs(charge-wave['freshQ'])<2e-10
    tab=defaultdict(list)
    for r in table('dust.csv'):
        n=r['steps']
        tab[r['f']].append(r)
        tol=(8256/n)**2
        assert abs(r['fresh']-amount)<1e-7*tol
        assert abs(r['freshQ']-charge)<4e-10*tol
        assert abs(r['freshQ']-r['storedQ']-r['chargeGap'])<3e-10*tol
        assert abs(r['incident']-r['returned']-r['energy']/2)<1e-12
        assert abs(r['loadR']-r['incident']-r['returned'])<1e-12
        assert abs(r['impulse']-r['fresh']-2*r['hit'])<1e-12
        assert abs(r['energy']-r['wallWork']-r['rho']*r['R']**3)<5e-9*tol
        assert r['ratio']>=1-1e-8*tol
        for key in 'inner outer kerr source wall charge'.split():
            assert 0<=r[key]<1.0e-8*tol,(key,r[key],n)
        assert r['amp']<1e-7*tol and r['ray']<1.6e-7*tol
        assert r['power']<1e-12 and r['thrust']<1e-12
    assert len(tab)==4
    front=runpy.run_path(str(root/'front.py'))['solve']()
    paths=defaultdict(list)
    for row in table('paths.csv'):
        paths[row['f']].append(row)
    assert set(paths)==set(tab)
    for f,trials in tab.items():
        assert [r['steps'] for r in trials]==[2064,4128,8256]
        lo,mid,hi=trials
        assert abs(hi['R']-mid['R'])<2e-8 and abs(hi['y']-mid['y'])<2e-8
        assert all(lo[k]>3*mid[k]>9*hi[k] for k in ['kerr','ray'])
        if f:
            assert all(0<r['first']-front['front']<=.516/r['steps'] for r in trials)
        else:
            assert all(r['first']==-1 and r['hit']==0 for r in trials)
            assert max(abs(hi[k]-front[k]) for k in 's y R k tau m rho Sigma'.split())<1e-8
        assert len(paths[f])==259 and paths[f][-1]['R']==hi['R']
        assert all(abs(a['s']-b['s'])<1e-13 for a,b in zip(paths[f],paths[0]) if a['u']<front['front'])
    fit=tab[sorted(tab)[2]][-1]
    assert .5503<fit['f']<.5505 and abs(fit['R']-wave['R'])<1e-7
    assert fit['y']<-.014<0<wave['y'] and fit['energy']>4*wave['energy']
    assert fit['storedQ']>8*wave['wallQ']
    print('Front',front['front'],'fitted power fraction',fit['f'])
    for name in 'R tau y m energy wallWork impulse loadR'.split():
        print(name,fit[name],wave[name])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    onset()
    dust(wave())

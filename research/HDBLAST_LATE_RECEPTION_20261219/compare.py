"""Two evolutions of late reception, nine histories and numerical event times."""
import argparse
import csv
from pathlib import Path
import runpy
from types import SimpleNamespace
import numpy as np
from numpy.polynomial import Chebyshev
if not __debug__:
    raise RuntimeError("Enable assertions")

HERE = Path(__file__).resolve().parent
m = SimpleNamespace(**runpy.run_path(str(HERE/'receive.py')))
w = SimpleNamespace(**runpy.run_path(str(HERE/'curvature.py')))
CASES = [(ell, rho, None) for ell in (2,4) for rho in (.25,1.,4.)] + [
    (2,1.,gamma) for gamma in (0.,3.,100.)]
CUT = .75
FIELDS = ('source','sample','beam','redshift','fraction','flux','dgeo','E4','R3geo','Mgeo')
CHANGE = dict(E4='Weyl', Wplus='w', Wminus='z')


def poly(x, k):
    return Chebyshev.fit(x['u'], x[k], len(x[k])-1, domain=[x['u'][0],x['u'][-1]])


def crossing(f, lo, hi):
    left = f(lo)
    assert left*f(hi)<0, (lo,hi,left,f(hi))
    for _ in range(52):
        mid = (lo+hi)/2
        if f(mid)*left>0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def extrema(x, k):
    f = poly(x,k)
    roots = f.deriv().roots()
    events = [t.real for t in roots if abs(t.imag)<1e-9 and m.RET<t.real<CUT]
    t = max([m.RET, CUT]+events, key=f)
    assert m.RET+.04 < t < CUT-.04
    return t, f(t)


def diagnostics(early, real, diff):
    # Maxima on the computed panel, and a bracketed late tidal reversal.
    flow, flux = extrema(diff,'flux')
    store, density = extrema(diff,'dgeo')
    tide = crossing(poly(diff,'E4'), .727, .74)
    assert flow < store < tide
    assert min(poly(diff,k)(tide) for k in ('flux','dgeo'))>0
    assert max(poly(diff,k)(tide) for k in ('Wplus','Wminus'))<0
    return dict(flux_peak_u=flow,flux_peak=flux,density_peak_u=store,
                density_peak=density,weyl_zero_u=tide,weyl_zero_r=poly(real,'r')(tide),
                weyl_zero_age=poly(real,'tau')(tide))


def project(data, times):
    u = data['u']
    return m.at_nodes(len(u))((times-u[0])/(u[-1]-u[0]))


def compare(ell, rate, gamma):
    # The second method is piecewise and includes both endpoints of each panel.
    low = m.solve(43,ell,rate,gamma,CUT,True)
    high = m.solve(49,ell,rate,gamma,CUT,True)
    early, real, diff = high
    x, y, checks = w.solve(23,ell,rate,gamma,CUT)
    line = diagnostics(*high)
    old = diagnostics(*low)
    event = max(abs(line[k]-old[k]) for k in ('flux_peak_u','density_peak_u','weyl_zero_u'))
    grid, cross = {}, {}
    for q, (data,coarse,ref) in enumerate(zip(high,low,[x,x,y])):
        t = ref['t']
        active = t<=m.RET if q==0 else t>=m.RET
        # At the early corner of the difference either copy is zero.
        at = project(data,t[active])
        other = project(coarse,data['u'])
        for k in FIELDS:
            key = (q==2,k)
            err = abs(at@data[k]-ref[CHANGE.get(k,k)][active])
            refine = abs(other@coarse[k]-data[k])
            cross[key] = max(cross.get(key,0.), max(err))
            grid[key] = max(grid.get(key,0.), max(refine))
    residuals = {k:max(max(abs(v[k])) for v in high)
                 for k in ['energy','temporal','seam','emitter','boundary','gauss','split']}
    print('case',ell,rate,gamma,'peak labels',*(format(line[k],'.11g') for k in
          ['flux_peak_u','density_peak_u','weyl_zero_u']),'event drift %.3g'%event)
    for name,errors in [('grid',grid),('independent',cross)]:
        print(name, 'full %.3g'%max(v for (flag,k),v in errors.items() if not flag),
              'difference',*(k+' %.3g'%errors[True,k] for k in FIELDS))
    print('residuals', *(k+' %.3g'%v for k,v in residuals.items()),flush=True)
    for label, field, panel, peak in [
            ('flux_peak_u', 'flux', 5, True), ('density_peak_u','dgeo',6,True),
            ('weyl_zero_u','Weyl',8,False)]:
        other = w.event(y,23,field,panel,peak)[0]
        print(label,'independent drift %.3g'%abs(line[label]-other))
        assert abs(line[label]-other)<3e-8
    # Compare the two null terms at the measured reversal itself.
    # The metric values use radial differentiation, not Bianchi transport.
    panel = slice(-23, None)
    t = line['weyl_zero_u']
    def at_root(k):
        return np.polynomial.Legendre.fit(y['t'][panel],y[k][panel],22)(t)
    for k in ('Wplus', 'Wminus'):
        direct = at_root(CHANGE[k])
        metric = poly(diff,k)(t)
        print(k, 'at crossing', metric, direct)
        assert max(metric,direct) < 0 and abs(metric-direct) < 2e-4*abs(direct)
    assert min(at_root(k) for k in ('y','flux','dgeo')) > 0
    assert event<1e-6 and max(residuals.values()) < 2e-9
    for err in (grid,cross):
        assert max(v for (small,k),v in err.items() if not small) < 1e-8
        assert max(v for (small,k),v in err.items() if small) < 3e-15
        assert err[True,'flux'] < 1e-20
        assert err[True,'E4'] < 5e-17 and err[True,'dgeo'] < 1e-17
    if ell==2 and rate==1 and gamma is None:
        first = crossing(poly(early,'fraction'),.2,.25)
        print('Early flux zero',first,'source',poly(early,'source')(first))
        assert abs(first-.229113134)<1e-7
        assert min(real['source'])>0 and max(real['fraction'])<0
        assert min(real['E4'])>0
    if ell==4 and rate==1 and gamma is None:
        full, increment = poly(real,'fraction'), poly(diff,'fraction')
        t1 = crossing(full,.62,.64)
        t2 = crossing(full-increment,.62,.64)
        print('Degree four zeros',t1,t2,'separation',t2-t1)
        assert abs(t1-.63183019)<1e-6 and t2>t1
    return high,line,grid,cross,event,residuals


def table(name, rows, write):
    path = HERE/name
    if write:
        with path.open('w',newline='') as f:
            out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    with path.open() as f:
        actual = list(csv.DictReader(f))
    assert len(actual)==len(rows)
    for a,b in zip(actual,rows):
        assert a.keys()==b.keys()
        for key in a:
            if key in ('ell','rate','gamma'):
                assert a[key]==str(b[key])
            else:
                small = key.startswith('change_') or key in ('flux_peak','density_peak')
                atol = 5e-18 if small else 3e-10
                assert np.isclose(float(a[key]), b[key],rtol=2e-6,atol=atol), (key,a[key],b[key])
    print(name,len(rows),'rows verified')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='Regenerate both tables')
    args = parser.parse_args()
    rows,times = [],[]
    for ell,rate,gas in CASES:
        (prior,x,y),line,grid,cross,event,resid = compare(ell,rate,gas)
        case = dict(ell=ell,rate=rate,gamma='fluid' if gas is None else gas)
        times.append({**case,**line})
        for u in [.55,.60,.625,.65,.675,.70,.725,.73,.74,.75]:
            at = project(x,np.array([u]))[0]
            row = dict(case,u=u,tau=at@x['tau'],r=at@x['r'],Q0=at@x['Q0'],R=at@x['R'])
            for key in FIELDS:
                row['full_'+key] = at@x[key]
                row['change_'+key] = at@y[key]
            rows.append(row)
    table('events.csv', times, args.write)
    table('cases.csv', rows, args.write)


if __name__=='__main__':
    main()

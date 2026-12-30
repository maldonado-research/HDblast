"""Check charge, characteristic flux, pressure work and normal stress at release."""
import csv
from math import isclose
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
path = here / 'current.csv'
runs = [g+'_'+c for g in ('pilot','mesh') for c in ('disabled','centered','offset')]


def integrate(name, data, result):
    import numpy as np
    from scipy.interpolate import CubicSpline
    R,k,rho,m = data[:,:4].T
    j,P,p = data[:,28:31].T
    assert data.shape[1] >= 39, 'Regenerate the launch with the current bulk.py'
    inc,ret,L,torque = data[:,35:39].T
    assert np.isfinite(data).all() and R[0] == 2 and abs(m[0]-8) < 1e-12
    assert abs(rho[0]) < 1e-14 and L[0] == 0 and min(k) > 0
    assert min(inc) >= 0 and min(ret) >= 0 and max(abs(inc-ret-4*j)) < 1e-12
    grad = (inc+ret)/2-2*P
    a = .0055**2*(data[:,9]+1)/R**2
    assert min(grad-35*a) >= -1e-12 and max(grad-63*a) <= 1e-12
    # Same release event as collect_wave.py. Independent integration in radius.
    stop = np.searchsorted(data[:,23],.640)
    assert 4 < stop < len(R)-4
    part = data[stop-4:stop+4]
    eta = CubicSpline(part[:,23],part[:,10])(.640)
    curve = CubicSpline(data[:,10],data)
    gate = curve(eta)
    assert abs(gate[23]-.640) < 1e-10 and gate[31] == 0 and gate[9] < 0
    with result.open() as src:
        info = next(csv.DictReader(src))
    finish = float(info['etaEnd'])
    assert info['run'] == name and eta < finish < data[-1,10]
    end = curve(finish)
    assert abs(end[0]-float(info['Rend'])) < 1e-8 and max(data[stop:,9]) < 0
    # After loading and trace driving cease, only the combined energy gravitates.
    assert abs(end[11]+end[26]-gate[11]-gate[26]) < 1e-6
    assert abs(gate[11]+gate[26]-float(info['D'])-float(info['H'])) < 1e-6
    for phase, start, row in [('launch', data[0], gate), ('release', gate, end)]:
        def I(y):
            return CubicSpline(R,y).integrate(start[0],row[0]).item()
        incoming = I(R**2*inc/(2*k))
        returned = I(R**2*ret/(2*k))
        expansion = I(-3*R**2*p)
        assert abs(incoming-returned-row[32]+start[32]) < 2e-7
        assert abs(expansion-row[33]+start[33]) < 1e-7
        yield dict(run=name, phase=phase, R=row[0], incoming=incoming, returned=returned,
                   expansion=expansion, proper=row[0]**3*row[2], mass=row[3],
                   mass_flux=I(-4*R**3*(1.125+rho)*j/k), mass_normal=I(-4*R**3*P),
                   charge=row[37], charge_flux=I(2e4*R**2*torque/k),
                   j=row[28], normal=row[29], combined=row[11]+row[26])


def check(rows):
    assert [(r['run'],r['phase']) for r in rows] == [(n,q) for n in runs for q in ('launch','release')]
    errors = []
    for r in rows:
        x = {k:float(v) for k,v in r.items() if k not in ('run','phase')}
        if r['phase']=='launch':
            proper, mass, charge = 0., 8., 0.
            combined = x['combined']
            assert x['incoming'] > x['returned'] > 0 and x['charge_flux'] > 0
        else:
            assert x['returned'] > x['incoming'] > 0 and x['charge_flux'] < 0
        assert x['expansion'] < 0 and x['mass_normal'] < 0 and x['normal'] > 0
        assert abs(combined-x['combined']) < 1e-6
        trace = 1e4*x['R']*x['proper']-x['combined']
        assert trace**2 >= (64*x['R']**2+35)*x['charge']**2 and trace > 0
        errors.append([abs(proper+x['incoming']-x['returned']+x['expansion']-x['proper']),
                       abs(mass+x['mass_flux']+x['mass_normal']-x['mass']),
                       abs(charge+x['charge_flux']-x['charge'])])
        proper, mass, charge = x['proper'], x['mass'], x['charge']
    largest = list(map(max, zip(*errors)))
    print('Maximum absolute errors in proper energy, one-gap mass and charge', *largest)
    assert all(x < t for x,t in zip(largest,(2e-7,3e-4,1.5e-4)))
    mesh = list(map(max, zip(*errors[6:])))
    print('Mesh only', *mesh)
    assert all(x < t for x,t in zip(mesh,(8e-9,3.1e-5,5.1e-6)))


def main():
    if not __debug__ or len(sys.argv)>3 or (len(sys.argv)==3 and sys.argv[2]!='--write'):
        raise SystemExit('python3 -IB current.py [CACHE [--write]]')
    if len(sys.argv)>1:
        import numpy as np
        rows = []
        for name in runs:
            with np.load(Path(sys.argv[1])/(name+'.npz')) as src:
                rows.extend(integrate(name,src['d'],Path(sys.argv[1])/(name+'_result.csv')))
        check(rows)
        if '--write' in sys.argv:
            with path.open('w',newline='') as f:
                out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
                out.writeheader()
                out.writerows(rows)
    with path.open() as f:
        saved = list(csv.DictReader(f))
    check(saved)
    if len(sys.argv)>1:
        for old,new in zip(saved,rows):
            for k in new:
                if k not in ('run','phase'):
                    assert isclose(float(old[k]),new[k],abs_tol=1e-8,rel_tol=1e-8), (old['run'],k)


if __name__=='__main__':
    main()

"""Total SO(2) test on the four-level launch. See charge.md for reconstruction."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
previous = here.parent / 'HDBLAST_ACTIVE_20261230'
cases = ('disabled', 'centered', 'offset')


def read(path):
    with path.open() as src:
        return {r['run']: r for r in csv.DictReader(src)}


def write(path, rows):
    with path.open('w', newline='') as dst:
        out = csv.DictWriter(dst, fieldnames=list(rows[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def summary(raw, name):
    import numpy as np
    from scipy.interpolate import CubicSpline
    R, k, rho, m = raw[:, :4].T
    j, P, p = raw[:, 25:28].T
    T, v, S = raw[:, 28:].reshape(-1, 3, 4).transpose(1, 0, 2)
    assert abs(rho[0]) < 1e-14 and R[0] == 2 and abs(m[0]-8)<1e-12 and min(k) > 0 and R[-1] > 4
    def dot(x, y):
        return (x*y).sum(axis=1)
    def cross(x, y):
        return dot(x[:, ::2], y[:, 1::2])-dot(x[:, 1::2], y[:, ::2])
    def integral(u):
        return CubicSpline(R, u).integrate(2., 4.).item()
    curve = CubicSpline(R, raw)
    end = curve(4.)
    assert end[9] < 0 and end[12] == 0
    def capacity(r):
        a = curve(r)
        t, w = a[:, 28:32], a[:, 32:36]
        return 500*r**4*(dot(w, w)-cross(t, w)**2/dot(t, t))
    r = np.linspace(3.2, 4., 8001)
    values = capacity(r)
    assert max(curve(r)[:, 9]) < 0
    row = dict(run=name, k=end[1], rho=end[2], m=end[3], H=end[11],
               incoming=integral(R**2*dot(S,S)/(2*k)),
               returned=integral(R**2*dot(2*v-S,2*v-S)/(2*k)),
               expansion=integral(-3*R**2*p),
               mass_flux=integral(-4*R**3*(1.125+rho)*j/k),
               mass_normal=integral(-4*R**3*P),
               charge_flux=integral(2e4*R**2*cross(T,S-v)/k),
               early=capacity(np.array([2.1962]))[0],
               late_peak=max(values), late_R=r[values.argmax()])
    for label, start in [('phi', 28), ('v', 32), ('S', 36)]:
        row.update({label+str(i): end[start+i] for i in range(4)})
    return row


def replay():
    import inspect
    import numpy as np
    from time import monotonic
    sys.path.insert(0, str(previous))
    import launch
    import wall
    # Recompile the same local wall function with extra observation columns only.
    source = inspect.getsource(wall.build)
    marker = 'energy-wt-wr,pump,Y2,E])'
    assert source.count(marker) == 1 and len(wall.fields) == 23
    extra = '''energy-wt-wr,pump,Y2,E,grad,kinetic,jw,pw,pressure])
        obs = j.concatenate([obs,trace.ravel(),vwall.ravel(),S.ravel()])'''
    env = vars(wall).copy()
    exec(compile(source.replace(marker, extra), '<wall with meters>', 'exec'), env)
    @lru_cache(None)
    def solver(cells):
        step = wall.jax.jit(env['build'](cells))
        def observed(*args):
            out = step(*args)
            observed.data = np.asarray(out[0])
            return out
        return observed
    launch.solver = solver
    launch.start = monotonic()
    for tag in ('pilot', 'mesh'):
        cells, N, L, dims, steps, _ = launch.grids[tag]
        wave = launch.Four(10, N, L, dims).ground()
        # With b=0 this zero source sets the whole added force and stress to zero.
        data, safe = map(np.asarray, solver(cells)(*launch.inputs('B', cells), 0.,
                                                 np.zeros((steps+1,3)), .462/steps))
        assert np.isfinite(data).all() and min(safe) >= -1e-12 and safe[-1] > 0
        yield summary(data, tag+'_disabled')
        for b in (0,1):
            launch.feedback(wave, tag, b)
            yield summary(solver(cells).data, tag+'_'+cases[b+1])


def derive(r, reference):
    name = r['run']
    data = {k: F(v) for k,v in r.items() if k != 'run'}
    def vector(key):
        return [data[key+str(i)] for i in range(4)]
    t,v,s = map(vector, ('phi','v','S'))
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    R, Z, xi = 4, F(1,20), F(1,10000)
    norm = dot(t,t)
    assert 0 < norm < F('0.0055')**2
    cross = sum(t[i]*v[i+1]-t[i+1]*v[i] for i in (0,2))
    A = 2*Z*R**2*norm/xi
    L = 2*Z*R**3*cross/xi
    K = Z*R**4*dot(v,v)/xi
    locked = L*L/(2*A)
    free = K-locked
    rotor = locked*16/(A+16)
    D = sum(lam*x*x for lam,x in zip((63,63,35,35),t))/R**2
    trace = K+Z*R**4*(D+64*norm)/xi
    n = [a-b for a,b in zip(v,s)]
    j = -dot(v,n)
    P = (dot(v,v)+dot(n,n)-D)/2
    residual = data['incoming']-data['returned']+data['expansion']-64*data['rho']
    dm = data['mass_flux']+data['mass_normal']-data['m']+8
    dl = data['charge_flux']-L
    W = F(reference['W'])
    assert abs(data['H']-F(reference['H'])) < F('1e-7')
    assert abs(trace+data['H']-256*data['rho']/xi) < F('1e-5')
    assert abs(data['k']**2-(F('1.125')+data['rho'])**2+1+F(1,16)-data['m']/256) < F('1e-10')
    assert abs(residual)<F('2e-8') and abs(dm)<F('0.00012') and abs(dl)<F('8e-6')
    assert 0 <= free < F('0.45') < data['late_peak'] < F('6.21') < W < 28 < data['early']
    assert 431 < rotor < 442 and j > 0 and P > 0
    fields = dict(trace=trace, kinetic=K, inertia=A, charge=L, locked=locked,
                  neutral=free, old_work=W, rotor=rotor, flux4=j, normal4=P,
                  work_error=residual, mass_error=dm, charge_error=dl)
    return dict(run=name, **{k:format(float(x),'.10g') for k,x in fields.items()})


def main():
    if not __debug__ or sys.argv[1:] not in ([], ['--replay'], ['--write']):
        raise SystemExit('python3 -B charge.py [--replay | --write]')
    inputs = here/'charge_inputs.csv'
    results = here/'charge.csv'
    if sys.argv[1:]:
        rows = list(replay())
        if '--write' in sys.argv:
            write(inputs, rows)
        else:
            saved = read(inputs)
            for row in rows:
                ref = saved[row['run']]
                for k,v in row.items():
                    if k != 'run':
                        assert abs(v-float(ref[k])) < 1e-8, (row['run'], k)
    source = read(inputs)
    assert set(source) == {tag+'_'+c for tag in ('pilot','mesh') for c in cases}
    ref = read(previous/'states.csv')
    rows = [derive(r, ref[key.replace('disabled','control')]) for key,r in source.items()]
    if '--write' in sys.argv:
        write(results, rows)
    assert rows == list(read(results).values())
    print('Neutral transfer, six R=4 endpoints and flux balances verified.')


if __name__=='__main__':
    main()

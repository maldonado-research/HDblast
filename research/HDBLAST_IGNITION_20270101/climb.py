"""Finite work on a closed wall, independent RK4 evolution of H. Python 3.11+."""
import csv
from math import exp, tanh, isclose
from pathlib import Path
import argparse

ROOT = Path(__file__).resolve().parent
DEFAULT = (.552, .05, .1, .05, .05)  # impulse, width, depth, drag, duration
COLS = 't N H phi v r m rho E acc K rad'.split()


def solve(params=DEFAULT, scale=1, samples=False, early=False):
    A, f, D, g, d = params
    def rhs(t, N, H, x, v, r, m):
        s = t/d
        j = 30*A/d*s*s*(1-s)**2 if 0 < s < 1 else 0.
        y = tanh(x/f)
        rho = r + .5*v*v + D*y*y
        c = .25*exp(-2*N)
        power = j*v
        return (H, c - 2*m*c*c - (1+rho)*(3*v*v+4*r) - power,
                v, j-(3*H+g)*v-2*D*y*(1-y*y)/f, g*v*v-4*H*r,
                -2*(1+rho+H)*power/(c*c) if power else 0.)

    def step(t, y, h):
        a = rhs(t, *y)
        b = rhs(t+h/2, *(l+h/2*i for l,i in zip(y,a)))
        c = rhs(t+h/2, *(l+h/2*i for l,i in zip(y,b)))
        k = rhs(t+h, *(l+h*i for l,i in zip(y,c)))
        return tuple(l+h/6*(i+2*(j+p)+q) for l,i,j,p,q in zip(y,a,b,c,k))

    def row(t, y):
        N,H,x,v,r,m = y
        c = .25*exp(-2*N)
        rho = .5*v*v+D*tanh(x/f)**2+r
        E = rho*(2+rho)+m*c*c
        return (t, *y, rho, E, H*H+rhs(t,*y)[1], c/H**2 if H else 0, 2*r/E)

    def event(t, y, h, k):
        l, u = 0., h
        sign = row(t,y)[k] > 0
        for _ in range(36):
            z = (l+u)/2
            if (row(t+z,step(t,y,z))[k] > 0) == sign:
                l = z
            else:
                u = z
        return row(t+z,step(t,y,z))

    y = (0., .5, 0., 0., 0., 8.)
    t = worst = 0.
    path, marks = [row(0.,y)], {}
    for stop, count, every in [(d, 200*scale, 10*scale),
                               (500., round((500-d)*500)*scale, 20*scale)]:
        t0 = t
        h = (stop-t)/count
        old = row(t,y)
        for i in range(count):
            t1 = t0+(i+1)*h
            y1 = step(t,y,h)
            new = row(t1,y1)
            worst = max(worst, abs(y1[1]**2+.25*exp(-2*y1[0])-new[8]))
            if y1[-1] < 0:
                marks['deficit'] = new
                return marks, path, worst
            if y1[1] <= 0:
                marks['stall'] = event(t,y,h,2)
                return marks, path, worst
            if t1 <= d:
                assert y1[3] >= 0 and y1[5] <= y[5]
            if 'exit' not in marks:
                if 'start' not in marks and old[9] <= 0 < new[9]:
                    marks['start'] = event(t,y,h,9)
                if 'turn' not in marks and old[4] > 0 >= new[4]:
                    marks['turn'] = event(t,y,h,4)
                if 'start' in marks and old[9] > 0 >= new[9]:
                    marks['exit'] = event(t,y,h,9)
                    if early:
                        return marks, path, worst
            if samples and ((i+1)%every == 0 or i+1 == count):
                if 'exit' not in marks or i+1 == count or (i+1)%(every*25) == 0:
                    path.append(new)
            t, y, old = t1, y1, new
        marks['pulse' if stop==d else 'cut'] = old
    return marks, path, worst


def emit(name, columns, values, write):
    path = ROOT/name
    if write:
        with path.open('w', newline='') as out:
            w = csv.writer(out, lineterminator='\n')
            w.writerow(columns)
            w.writerows(values)
    with path.open(newline='') as inp:
        data = csv.reader(inp)
        assert next(data)==columns
        for row, saved in zip(values, data, strict=True):
            for field, v, x in zip(columns, row, saved, strict=True):
                if isinstance(v, str):
                    assert x == v
                else:
                    eps = 2e-11 if field in ("acc", "phi", "v") else 0.
                    assert isclose(v, float(x), rel_tol=2e-7, abs_tol=eps), (v,x)


def sweep():
    for param, values in [(0, (0.,.4,.50,.52,.54,.55,.551,.5514,.55141,.552,.553,.58)),
                          (1, (.0495,.0505)), (3, (.045,.055)), (4, (.04,.06))]:
        for x in values:
            p = list(DEFAULT)
            p[param] = x
            marks, _, err = solve(p, early=True)
            status = list(marks)[-1]
            z = marks[status]
            a = marks.get('start')
            delta = z[1]-a[1] if status == 'exit' else ''
            assert err < 1e-8
            if not p[0]:
                assert status=='stall' and abs(z[0]-2) < 1e-8
            if p[0]==.58:
                assert status=='deficit'
            yield [*p,status,z[0],z[1],z[6],delta]


def main(write):
    marks, path, worst = solve(scale=4, samples=True)
    assert list(marks)==['pulse','start','turn','exit','cut']
    assert worst < 3e-12
    assert 64.52598 < marks['exit'][1]-marks['start'][1] < 64.526
    assert marks['cut'][-1] > .999999 and marks['cut'][-2] < 1.36e-54
    emit('events.csv', ['event']+COLS, [[k,*v] for k,v in marks.items()], write)
    emit('path.csv', COLS, path, write)
    print('H evolution, maximum absolute constraint residual', worst, flush=True)
    for scale in (1,2):
        m, _, err = solve(scale=scale)
        assert err < 4e-10/scale**4
        assert abs(m['exit'][1]-marks['exit'][1]) < 4e-7/scale**4
        assert abs(m['cut'][2]/marks['cut'][2]-1) < 6e-5/scale**4
        print('Refinement',scale,err,m['exit'][1],m['cut'][2],flush=True)
    emit('sweep.csv','A f D Gamma duration status t N m e_folds'.split(),list(sweep()),write)
    print('Background, refinement and pulse comparisons passed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    main(parser.parse_args().write)

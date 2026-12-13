"""Two-endpoint Dirac cost on the archived field interpolants. See windows.md."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from hashlib import sha256

import numpy as np

if not __debug__:
    raise SystemExit("Assertions must be enabled.")

scale = 10**24
pi_lo, pi_hi = F('3.141'), F('3.142')
q, U, m2 = F('.303'), F('.22'), F('.082')
assert F('.28612')**2 < m2 and F('3.316')**2 < 11
# exp(1) in (2.7, 2.72), log(99)<4.6 and exp(3.5)>32 by Taylor.
def series(x):
    term = total = F(1)
    for i in range(1, 21):
        term *= x/i
        total += term
    return total, total + term*x/(21-x)


assert F('2.7') < series(F(1))[0] < series(F(1))[1] < F('2.72')
assert series(F('4.6'))[0] > 99 and series(F('3.5'))[0] > 32
assert pi_lo*9600*U**2/400 > F('3.5')


def root(x):
    return F(isqrt(int(x*scale**2)), scale)


def exp_minus(x):
    assert x >= 0
    j = max(0, int((1-x/2**20)*scale))
    for _ in range(20):
        j = j*j//scale
    return F(j, scale)


def measure(d, center):
    """Exact rational knots. Track transverse variation relative to the net axis."""
    pick = abs(d['s']-center) <= 4800
    s, alpha, a, b = ([F(float(x)) for x in d[k][pick]] for k in ('s','alpha','y3','y12'))
    assert len(s) == 41 and s[20] == center and b[19] < b[20] > b[21]
    assert all(y-x == 240 for x,y in zip(s, s[1:]))
    dt = [120*(1/x+1/y) for x,y in zip(alpha,alpha[1:])]
    assert 9600 <= sum(dt) < 9601

    def impulse(v):
        return sum(t*(x+y)/2 for t,x,y in zip(dt,v,v[1:]))

    I, J = impulse(a), impulse(b)
    assert abs(I) < 1 and 115 < J < 116
    # Approximate ratio with certified absolute error for the integral.
    ratio = F(int(I/J*scale), scale)
    c = [x-ratio*y for x,y in zip(a,b)]
    assert min(b) > 0
    var = sum(t*(abs(x)+abs(y))/2 for t,x,y in zip(dt,c,c[1:])) + J/scale
    return (F(int(abs(I)*scale)+1,scale), F(int(J*scale),scale),
            F(int(var*scale)+1,scale))


def lower(I, J, var, same, n=400):
    error = q*q*U**2*(m2+U**2)*F('4.6')/(4*pi_lo**2)
    total = 0
    for i in range(4*n, 5*n):
        lo, hi = F(i,5*n), F(i+1,5*n)
        l = root(2*(hi if same else 1-lo)) + F(1,scale)
        L = F('3.316')*lo**5*J-l*I
        S = F('.98')*L
        assert 0 < S < L < 400
        v = pi_hi*9601*(m2+(l*var/2)**2)/S
        G = q*q*L*S**2*exp_minus(v)*F(31,32)/(2*pi_hi**3*F('2.72')**2*9601)
        total += max(0,root(G)-root(error)-F(1,scale))**2
    return total/(5*n)


if __name__ == '__main__':
    archive = Path(__file__).with_name('paths.npz')
    assert sha256(archive.read_bytes()).hexdigest() == 'ad4722e2b42e94bbbaa482b5b7605b3651d2511a6a65c986656bb5e032590890'
    centers = [(431760,491760,549360), (424560,480960,536640)]
    paths = np.load(archive, allow_pickle=False)
    for name in ('mainsame0','mainsame1','mainapart0','mainapart1'):
        d = dict(zip(paths['labels'], paths[name].T))
        assert d['s'][0] == 0 and d['s'][-1] < 750000 and np.all(np.diff(d['s']) > 0)
        assert np.all((d['alpha'] > .99998) & (d['alpha'] <= 1))
        assert all(np.max(abs(d[k])) < .04 for k in ('y3','y12'))
        for center in centers[int(name[-1])]:
            I,J,var = measure(d,center)
            result = lower(I,J,var,'same' in name)
            print(f'{name:10} {center}  I_abs~{float(I):.7f}  J~{float(J):.5f}  '
                  f'V~{float(var):.7f}  lower (×1e-6) {int(result*10**9)/1000:.3f}')
            assert result > F('.0000125')

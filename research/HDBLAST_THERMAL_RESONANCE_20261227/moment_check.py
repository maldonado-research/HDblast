"""Independent quadrature of the angular moment inequalities. NumPy and SciPy."""
from math import sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre

if not __debug__:
    raise SystemExit('Enable assertions')

e, ref, offset = 1.8, .10278215, 1e-8
tau = .00016
first, last, end = .10001, .5195, .52
a = sqrt(1+e*e)
g = 3*a/e-e/a
init = (a-sqrt(a*a-8/e**2))/(2*e)
p_fast, p_slow = [.032+.7744/(2*i+.8) for i in (1,2)]


def D(q):
    t = np.cbrt(q)**2
    return t/(1+np.sqrt(1-t))


def evaluate(n):
    # Integrate the density in age without using the closed form.
    solution = solve_ivp(lambda s,v:-v*(g-8*v)*(np.sin(5*np.pi*s)**2 if s<.1 else 1),
                         [0,end],[init],method='DOP853',dense_output=True,
                         max_step=.1/n,atol=3e-15,rtol=3e-14)
    assert solution.success
    x, w = roots_legendre(n)
    x, w = (x+1)/2, w/2
    v = x**3/2
    G = v+(np.cbrt(v)+1-np.cbrt(1-v))/8
    weight = w*1.5*x**2

    def moments(s, heat):
        sigma = solution.sol(s)[0]
        J = sigma*(g-8*sigma)
        C = 800*(sigma/ref)**2.5
        f = 1.01*J/C
        angles = f[:,None]*G
        d = (D(offset+angles)+D(offset+1.25*f[:,None]-angles)) @ weight
        cut = D(offset+.01*f)
        K = e/(6*(a-2*e*sigma))
        hot = sigma-(K*J*d+(2/3)*1.4*tau*J if heat else 0)
        cap = 1.00004*800*(hot/ref)**2.5
        q = offset+f[:,None]*(.01+1.24*x)
        incoming = cap*1.24*f*((D(q)-cut[:,None]) @ w)
        return J*(d-cut), incoming, J*(D(offset+1.25*f)-cut)

    initial = .0002435*moments(np.array([first]),False)[2][0]
    need, incoming, peak = moments(last+(end-last)*x,False)
    final = (end-last)*np.dot(w*np.exp(-2*(end-last)*x/tau),
                              need/p_slow-(1/p_slow-1/p_fast)*peak/2-incoming)
    changes = []
    for heat in (True,False):
        need, incoming, _ = moments(first+(last-first)*x,heat)
        changes.append((last-first)*np.dot(w,.8*incoming-need)/1.6)
    return np.array([initial,final,*changes,final-initial-changes[0],
                     final-initial-changes[1]])


if __name__ == '__main__':
    rows = np.array([evaluate(n) for n in (48,96,192)])
    print('Initial cap, terminal floor, change with and without heat debit, both gaps')
    print(rows)
    assert max(abs(rows[-1]-rows[-2])) < 1e-14
    start, finish, delta, gross, gap, other = rows[-1]
    assert start < 3.68e-8 and finish > 3.72e-8 and delta < -5e-9
    assert gap > 5e-9 and other < 0

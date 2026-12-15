"""Leading-order temperature and scale tests for all 48 archived calibrations."""
import csv
from math import isclose, pi, sqrt

B, D = .1, .1  # upper limits on kappa_h/k_s and k_s/M_5s
T_FREE = (sqrt(33) - 5)/4
T_SHARED = (sqrt(105) - 9)/12


def density(t):
    return (1-t)**4/(1+2*t)


def charge(t):
    return sqrt(t)*(1-t)/(1+2*t)


def frontier(H, Q, W, J, shared):
    """Optimize with eta = r_J = 1 and k_s <= F. Check the maximizing scales."""
    def gravity(t):
        return (J*D**3*density(t))**.25

    def coupling(t):
        a = sqrt(3*J/(2*Q))*charge(t)
        if shared:
            return (2*pi*H/W*(J*density(t))**(1/3)*a)**(3/7)
        return sqrt(B*a)

    peak = T_SHARED if shared else T_FREE
    lo, hi = 0., peak
    if gravity(peak) < coupling(peak):
        for _ in range(60):
            mid = (lo+hi)/2
            if gravity(mid) < coupling(mid):
                hi = mid
            else:
                lo = mid
    t = hi
    X = min(gravity(t), coupling(t))
    # Reconstruct the independent parameters and substitute into Eqs. 24 and 25.
    C = J*density(t)/X**4
    kappa = 2*pi*H*X                       # kappa_h L
    k = W/C**(1/3) if shared else kappa/B   # k_s L
    F = kappa*sqrt(3*C*t/(2*Q*(1+2*t)))/(1-t)
    assert kappa/k <= B*(1+1e-10) and k/F <= 1+1e-10
    assert C**(-1/3) <= D*(1+1e-10)
    assert isclose(1.5*C*t*(kappa/F)**2/((1-t)**2*(1+2*t)), Q, rel_tol=1e-12)
    assert isclose(3*C*kappa**4/(32*density(t)), 1.5*pi**4*H**4*J, rel_tol=1e-12)
    for j in range(1, 1000):
        assert min(gravity(j/1000), coupling(j/1000)) <= X*(1+1e-10)
    return X, t, C, k, F


def run(previous_dir):
    data = []
    with (previous_dir/'calibration.csv').open() as stream:
        for row in csv.DictReader(stream):
            H, Q, W, A, r, old = (float(row[key]) for key in
                                   ('H', 'Q', 'M5L', 'As', 'r', 'T_over_H'))
            ell2 = W**3
            assert isclose(2*H**2/(pi*pi*ell2*A), r, rel_tol=1e-11)
            assert isclose(float(row['g']), 3*Q*H, rel_tol=1e-12)
            w = (old*H)**4*pi*pi*106.75/(180*ell2)
            delta = 4*w/H**2
            J = 2*delta/(pi**6*A*r)
            common = (4*w)**.25/(pi*H)
            assert isclose((J/ell2)**.25, common, rel_tol=1e-11)
            assert isclose(J/old**4, 106.75/(45*pi*pi), rel_tol=1e-11)
            cap = sqrt(3*J/(2*Q))*charge(T_FREE)
            free = frontier(H, Q, W, J, False)
            same = frontier(H, Q, W, J, True)
            assert 0 < common < 1 and same[0] <= free[0]*(1+1e-10)
            assert cap/old**2 < 1
            item = dict(case=row['case'], g=float(row['g']), n=int(row['n']),
                        start=float(row['start']), thermal=int(row['thermal']),
                        H=H, Q=Q, W=W, delta=delta, J=J, X_old=old,
                        X_common_neutral=common, alpha_common_min=1/(2*pi*common),
                        kappaL_old=2*pi*H*old, F_over_kappa_old_max=cap/old**2)
            for prefix, values in [('free', free), ('shared', same)]:
                for key, value in zip(('X','t','C','kL','FL'), values, strict=True):
                    item[prefix+'_'+key] = value
            # Interior test at X=10, q=1/3 and k_s=12 kappa_h, independent sector.
            C10 = J*density(1/9)/10000
            item['trial_C'] = C10
            item['trial_k_over_F'] = 1200/(sqrt(3*J/(2*Q))*charge(1/9))
            data.append(item)
    assert len(data) == 48
    return data

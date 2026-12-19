"""Finite-time scalar response of a stiff layer with a pure AdS core, ell=2.

Run python3 -I -B independent.py with Python 3.10+ and mpmath 1.3.0.
The time variable is the background source proper time. The three cutoffs
are for saturated emission at e=9/5 on the common vacuum launch slice.
The last cutoff assumes undisturbed evolution after first possible return.
These are linear predictions conditional on the specified core geometry.

The displacement xi is measured in proper normal distance. Its initial
coefficient is one. Density, marker density and response perturbations
start at zero. Initial normal speed and tangential velocity potential vary.
The split case assigns equal gains to T=0.1 and T=1. The limits T=0 and
T=infinity use delta z=n/4 and delta z=0 respectively.
"""
from mpmath import mp


with mp.workdps(50):
    e = mp.mpf(9)/5
    A = mp.sqrt(1+e*e)
    a, c = e/A, A/e  # lapse and angular scale perturbations per unit xi
    g = 3*c-a
    sigma0 = (A-mp.sqrt(A*A-8/e**2))/(2*e)
    k2 = 8/e**2
    kappa2 = k2-3/e**2-1/A**2
    clocks = tuple(map(mp.mpf, ('0.43696943498694176839568720450865415008',
                                '0.50490940702548449166224996736836916998',
                                '0.78910003014914645098310384006183506637')))


def background(t):
    """Exact discharge for p=Sigma and J=Sigma*(g-8*Sigma)."""
    return g/(8+(g/sigma0-8)*mp.exp(g*t))


def step(t, dt, y, modes, order, scaled):
    """Taylor advance at fixed proper time.

    Write delta U_i = v grad_i Y and n = delta N. With beta = J/Sigma,
    n' = k^2 v - 3 c xi', delta J = (g-16 Sigma) delta Sigma + Sigma F.
    Use P = 2 Sigma v and d = delta Sigma in the primary integration.
    P' = -beta P/2 - d - 2 Sigma a xi
    d' = k^2 P - 6 Sigma c xi' - delta J - a J xi
    The scaled check instead evolves v and q = d/(2 Sigma).
    """
    x, p, V, Q, n, *markers = ([initial] for initial in y)
    sigma = [background(t)]
    inv = [1/(2*sigma[0])]
    beta, J, F = [], [], []
    for j in range(order):
        def prod(u, v):
            return mp.fdot(u[:j+1], v[j::-1])

        beta.append((g if j == 0 else 0)-8*sigma[j])
        J.append(prod(sigma, beta))
        F.append(mp.fsum(h*(n[j]/4 if T == 0 else z[j])
                         for (T, h), z in zip(modes, markers)))
        if scaled:
            dn = k2*V[j]-3*c*p[j]
            dV = -a*x[j]-Q[j]+prod(beta, V)/2
            dQ = dn+8*prod(sigma, Q)-(F[j]+a*prod(beta, x))/2
        else:
            dn = k2*prod(inv, V)-3*c*p[j]
            dV = -prod(beta, V)/2-Q[j]-2*a*prod(sigma, x)
            dJ = g*Q[j]-16*prod(sigma, Q)+prod(sigma, F)
            dQ = k2*V[j]-6*c*prod(sigma, p)-dJ-a*prod(J, x)
        for (T, _), z in zip(modes, markers):
            z.append((n[j]/4-z[j])/(T*(j+1)) if T else mp.zero)
        x.append(p[j]/(j+1))
        p.append((kappa2*x[j]-F[j])/(j+1))
        V.append(dV/(j+1))
        Q.append(dQ/(j+1))
        n.append(dn/(j+1))
        sigma.append(-J[j]/(j+1))
        # (1/(2 Sigma))' = g/(2 Sigma) - 4.
        inv.append((g*inv[j]-(4 if j == 0 else 0))/(j+1))
    return tuple(mp.polyval(column[::-1], dt) for column in (x, p, V, Q, n, *markers))


def solve(modes, speed, velocity, scaled):
    """Return (xi, xi', v, delta Sigma, delta N, F) at each cutoff."""
    if not (all(T >= 0 and h > 0 for T, h in modes) and
            abs(mp.fsum(h for T, h in modes)-1) < mp.mpf('1e-40')):
        raise ArithmeticError('Marker data')
    order = 32 if scaled else 44
    limit = min([mp.mpf('.1')]+[2*T for T, h in modes if T > 0])
    if not scaled:
        limit *= mp.mpf('.8')
    v0 = velocity if scaled else 2*sigma0*velocity
    y = (mp.one, speed, v0, mp.zero, mp.zero, *(mp.zero for _ in modes))
    t = mp.zero
    records = []
    for stop in clocks:
        count = int(mp.ceil((stop-t)/limit))
        dt = (stop-t)/count
        for _ in range(count):
            y = step(t, dt, y, modes, order, scaled)
            t += dt
        x, p, V, Q, n, *markers = y
        S = background(stop)
        v, d = (V, 2*S*Q) if scaled else (V/(2*S), Q)
        F = mp.fsum(h*(n/4 if T == 0 else z) for (T, h), z in zip(modes, markers))
        records.append((x, p, v, d, n, F))
    return records


def compare(modes, speed, velocity):
    fine = solve(modes, speed, velocity, False)
    coarse = solve(modes, speed, velocity, True)
    delta = max(abs(v-w) for y, z in zip(fine, coarse) for v, w in zip(y, z))
    if not delta < mp.mpf('1e-20'):
        raise ArithmeticError('Variable and order refinement')
    return fine, delta


def main():
    kappa = mp.sqrt(kappa2)
    labels = ('six', 'return', 'limit')
    elapsed = ('0.29484362156008280937170015085592178613',
               '0.33560526011190438831803259266562401958',
               '0.49612753003608132314827487508030737383')
    for stop, label, expected in zip(clocks, labels, elapsed):
        u = mp.quad(lambda t: 1/(A-2*e*background(t)), [0, stop])
        if abs(u-mp.mpf(expected)) > mp.mpf('1e-35'):
            raise ArithmeticError('Discharge clock')
        print(label, 'proper time', mp.nstr(stop, 18), 'Sigma', mp.nstr(background(stop), 18))

    experiments = [(s, [(mp.mpf(s), mp.one)]) for s in ('0', '.01', '.1', '1', '10', 'inf')]
    experiments.append(('split', [(mp.mpf('.1'), mp.one/2), (mp.one, mp.one/2)]))
    changes = []
    print("At six for zero initial velocities, T, xi, xi', v, delta Sigma, delta N, F")
    primary = {}
    for label, modes in experiments:
        records, delta = compare(modes, mp.zero, mp.zero)
        primary[label] = records
        changes.append(delta)
        print(label, *(mp.nstr(u, 16) for u in records[0]))

    print('Displacement at six, return and the unperturbed limit')
    for speed, v0 in ((mp.zero, mp.zero), (-kappa, mp.zero), (kappa, mp.zero),
                      (mp.zero, mp.mpf('.27')), (mp.zero, mp.one)):
        values = {}
        print("Initial xi', v", mp.nstr(speed, 10), v0)
        for label, modes in experiments:
            if speed == 0 and v0 == 0:
                records = primary[label]
            else:
                records, delta = compare(modes, speed, v0)
                changes.append(delta)
            values[label] = records[0][0]
            print(label, *(mp.nstr(row[0], 17) for row in records))
            if label == 'inf':
                for row, t in zip(records, clocks):
                    exact = mp.cosh(kappa*t)+speed*mp.sinh(kappa*t)/kappa
                    if not abs(row[0]-exact) < mp.mpf('1e-35'):
                        raise ArithmeticError('No-response solution')
        if v0 == mp.mpf('.27'):
            if not values['.1'] < values['1'] < values['inf'] < values['.01'] < values['0']:
                raise ArithmeticError('Intermediate response example')
    print('Maximum difference in the two formulations', mp.nstr(max(changes), 6))


if __name__ == '__main__':
    with mp.workdps(50):
        main()

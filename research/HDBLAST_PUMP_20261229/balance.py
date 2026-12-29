"""Rational checks of the pump, improved pressure and round junction. Python 3."""
from fractions import Fraction as Q
from itertools import product


if not __debug__:
    raise SystemExit("Run with assertions enabled")


XI = Q(1, 10000)
TENSION = Q(9, 8)
Z = Q(1, 20)
MU2 = Q(5, 7)
PHIC = Q(5, 3)
G2 = Q(385, 144)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def torque(a, b):
    return sum(a[i]*b[i+1]-a[i+1]*b[i] for i in (0, 2))


def oscillators(x, p, state, direction=1):
    """Three complete multiplets at a common potential, with exact square roots."""
    V = G2*x*x
    Vprime = 2*G2*x*p
    freqs = (Q(1), Q(2), Q(3)) if not x else tuple(Q(a, 12) for a in (23, 31, 41))
    energy = delta = work = raw = counter = harmonic = Q(0)
    for n, w in enumerate(freqs, 1):
        assert w*w == n*n + V
        scale, cross = Q(1), Q(0)
        if state == "mixed phases":
            scale, cross = Q(n+1, n+2), direction*Q((-1)**n, 2*n+1)
        elif state in ("wide", "narrow") and n == 1:
            scale = Q(2) if state == "wide" else Q(1, 2)
        var_q = scale/(2*w)
        var_pi = (Q(1, 4)+cross**2)/var_q
        qp = 2*cross
        pp = -2*w*w*cross
        cp = var_pi-w*w*var_q
        assert var_q*var_pi-cross**2 == Q(1, 4)
        assert qp*var_pi+var_q*pp-2*cross*cp == 0
        N = (var_pi+w*w*var_q-w)/(2*w)
        shift = var_q-1/(2*w)
        assert N >= 0 and (w*shift-N)**2 <= N*(N+1)
        energy += n*n*w*N
        delta += n*n*shift
        # Differentiate the full oscillator and the reference energy independently.
        raw += n*n*(pp+Vprime*var_q+w*w*qp)/2
        counter += n*n*Vprime/(4*w)
        work += n*n*Vprime*shift/2
        harmonic += Q(1, n)
    assert raw-counter == work == G2*x*p*delta
    assert max(abs(delta)-energy, Q(0))**2 <= energy*(energy+harmonic)
    if state == "vacuum":
        assert energy == delta == work == 0
        if x*p:
            assert raw == counter != 0
    return energy, delta, raw-counter


def junction(R, k, phi_scale, x, p, b, state, direction, fixed=False):
    """Dots use shell proper time. Primes use conformal time."""
    phi = [phi_scale*PHIC*Q(i, 5) for i in (1, 2, 2, 4)]
    v = [direction*Q(i, 9) for i in (3, -1, 2, 5)]
    incoming = [Q(i, 7) for i in (-2, 5, 7, 1)]
    if direction == -1:
        incoming = [s+2*u for s, u in zip(incoming, v)]
    normal = [u-s for u, s in zip(v, incoming)]
    outgoing = [u+a for u, a in zip(v, normal)]
    lam = [Q(i)/R**2 for i in (63, 63, 35, 35)]
    grad = [a*c for a, c in zip(lam, phi)]
    D = dot(phi, grad)
    M = MU2*dot(phi, phi)
    flux = -dot(v, normal)
    bulk = (dot(v, v)+dot(normal, normal)-D)/2
    assert 4*flux == dot(incoming, incoming)-dot(outgoing, outgoing)
    assert 4*bulk == dot(incoming, incoming)+dot(outgoing, outgoing)-2*D

    bracket = max(dot(phi, phi)/PHIC**2-1, Q(0))
    assert bracket == max(phi_scale**2-1, Q(0))
    F = bracket**3
    gradF = [6*bracket**2*a/PHIC**2 for a in phi]
    T = Q(5, 2) if fixed else R
    d = x-T*b
    A = T**2*F*d*d/2
    Ax = T**2*F*d
    AR = Q(0) if fixed else R*F*d*(x-2*R*b)
    Aphi = [T**2*d*d*f/2 for f in gradF]
    K = (x*x+p*p)/2
    E, delta, Ep = oscillators(x, p, state, direction)
    H = K+A+E
    pprime = -x-Ax-G2*x*delta
    Kprime = p*(pprime+x)
    assert Kprime+Ep == -Ax*p
    # Differentiate the potential T^4 F (x/T-b)^2 / 2 with T=R or 5/2.
    X = x/T
    scale_rate = Q(0) if fixed else k
    Xdot = p/(R*T)-scale_rate*X
    Adot = 4*scale_rate*A+T**4*((X-b)**2*dot(gradF, v)/2+F*(X-b)*Xdot)
    Hdot = Adot+(Kprime+Ep)/R
    assert Hdot == k*R*AR+dot(Aphi, v)
    density = XI*H/R**4
    pressure = XI*(H-R*AR)/(3*R**4)
    if fixed:
        assert 3*pressure == density
    else:
        assert 3*pressure-density == XI*F*((X-b)*X-2*(X-b)**2)
    assert XI*(Hdot-k*H)/R == XI*dot(Aphi, v)/R-3*k*R**3*pressure
    density_dot = XI*(Hdot-4*k*H)/R**4
    if not F:
        assert Hdot == 0 and 3*pressure == density
        assert abs(Ep) == abs(G2*x*p*delta) <= G2*K*abs(delta)
    if not x and not p and state == "vacuum":
        assert pprime == T**3*F*b
        assert density == XI*(T/R)**4*F*b*b/2
        if not fixed:
            assert pressure == -density

    recoil = [-XI*(T/R)**4*(X-b)**2*f/(4*Z) for f in gradF]
    assert all(2*Z*R**3*a == -XI*c/R for a, c in zip(recoil, Aphi))
    assert torque(phi, recoil) == 0
    assert density_dot+3*k*(density+pressure)+2*Z*dot(v, recoil) == 0
    acc = [-a/Z-3*k*u-l-MU2*f+r for a, u, l, f, r in zip(normal, v, grad, phi, recoil)]
    charge = Z*R**3*torque(phi, v)
    charge_dot = 3*k*charge+Z*R**3*torque(phi, acc)
    assert charge_dot == -R**3*torque(phi, normal)
    rho = Z*(dot(v, v)+D+M)+density
    pressure_total = Z*(dot(v, v)-D/3-M)+pressure
    rho_dot = 2*Z*(dot(v, acc)+dot(grad, v)-k*D+MU2*dot(phi, v))+density_dot
    assert rho_dot+3*k*(rho+pressure_total) == 2*flux
    sigma = TENSION+rho
    mass = R**4*(k*k-sigma*sigma+1+1/R**2)
    mass_dot = -4*R**4*(sigma*flux+k*bulk)
    k_dot = 1/R**2-2*mass/R**4-3*sigma*(rho+pressure_total)-2*bulk
    assert 2*k*k_dot == 2*sigma*rho_dot+2*k/R**2+(mass_dot-4*k*mass)/R**4

    even = (normal, bulk, rho, pressure_total, acc, charge_dot, H, E, delta, pprime, mass, k_dot)
    odd = (flux, rho_dot, charge, Hdot, Ep, mass_dot)
    return even, odd


def onset():
    """Right Taylor coefficients on a prescribed moving background through order 21."""
    def mul(left, right):
        result = [Q(0)]*(len(left)+len(right)-1)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                result[i+j] += a*b
        return result

    def pair(left, right, degree):
        return sum((a*b for a, b in zip(left, right[degree::-1])), Q(0))

    def starts(series, k, value):
        assert not any(series[:k]) and series[k] == value != 0

    # These profiles prescribe only the radius and the uncut threshold argument.
    R, b = [Q(2), Q(1, 5)], Q(3, 4)
    u = [Q(0), Q(3, 2), Q(-1, 7)]
    spring = mul(mul(R, R), mul(u, mul(u, u)))
    x, p, d, V, delta, energy = [Q(0)], [Q(0)], [], [], [], []
    modes = {n: ([Q(1, 2*n)], [Q(n, 2)], [Q(0)], [], []) for n in range(1, 4)}
    for k in range(22):
        V.append(G2*pair(x, x, k))
        d.append(x[k]-(b*R[k] if k < len(R) else 0))
        delta.append(Q(0))
        energy.append(Q(0))
        for n, (qq, pp, cc, w, ref) in modes.items():
            # Determine omega from omega^2=n^2+V and ref from 2 omega ref=1.
            w.append(Q(n) if k == 0 else (V[k]-sum(w[j]*w[k-j] for j in range(1, k)))/(2*n))
            ref.append(Q(1, 2*n) if k == 0 else -sum(w[j]*ref[k-j] for j in range(1, k+1))/n)
            mass_qq = n*n*qq[k]+pair(V, qq, k)
            energy[k] += n*n*(pp[k]+mass_qq-w[k])/2
            delta[k] += n*n*(qq[k]-ref[k])
            pp.append(-2*(n*n*cc[k]+pair(V, cc, k))/(k+1))
            cc.append((pp[k]-mass_qq)/(k+1))
            qq.append(2*cc[k]/(k+1))
        p.append(-(x[k]+pair(spring, d, k)+G2*pair(x, delta, k))/(k+1))
        x.append(p[k]/(k+1))
    a = R[0]**3*b*u[1]**3
    v10 = G2*a*a/400
    harmonic = sum(Q(1, n) for n in modes)
    starts(mul(spring, mul(d, d)), 3, R[0]*b*a)
    starts(p, 4, a/4)
    starts(x, 5, a/20)
    starts(V, 10, v10)
    starts(delta, 10, harmonic*v10/4)
    for n, (qq, *_) in modes.items():
        starts(qq[1:], 11, -v10/(132*n))
    starts(energy, 20, harmonic*v10**2/16)
    assert energy[21] == harmonic*pair(V, V, 21)/16


def main():
    cases = 0
    for R, k, scale, x, p, b, state in product(
        (Q(2), Q(5, 2)), (Q(0), Q(3, 11)), (Q(1, 2), Q(1), Q(6, 5)),
        (Q(-1), Q(0), Q(1)), (Q(0), Q(4, 7)), (Q(0), Q(1, 2), Q(-2, 3)),
        ("vacuum", "mixed phases", "wide", "narrow")
    ):
        for fixed in (False, True):
            even, odd = junction(R, k, scale, x, p, b, state, 1, fixed)
            rev_even, rev_odd = junction(R, -k, scale, x, -p, b, state, -1, fixed)
            assert even == rev_even and odd == tuple(-a for a in rev_odd)
        cases += 1
    first, _, forward = oscillators(Q(1), Q(1), "wide")
    second, _, reverse = oscillators(Q(1), Q(1), "narrow")
    assert first == second == Q(23, 96)
    assert forward == -2*reverse == Q(385, 552)
    onset()
    print(cases, "rational shell states and their time reversals passed for both radius laws")
    print("Equal oscillator energy", first, "with conformal rates", forward, "and", reverse)
    print("Empty launch series through order 21 passed")


if __name__ == "__main__":
    main()

"""Exact derivative checks of the incident response for fixed scalar harmonics.

Run python3 -I -B transmission.py. Fractions use auxiliary radii with
rational sqrt(1+e²). Only the final benchmark uses floating point.
"""
from fractions import Fraction as F
from math import comb, exp, sqrt


def exact(e, A, ell, S, incident, rate, gain):
    """Evolve one-sided Taylor derivatives at the source, including the bulk."""
    assert A*A == 1+e*e
    a, c = e/A, A/e
    d, g = c-a, 3*c-a
    L = ell*(ell+2)
    lam, D = L/e**2, (L-3)/e**2
    assert S > 0 and g > 8*S and D > 0
    count = 7
    names = ("m p E M P b K Z kappa theta q clock nu y Fdrive "
             "wcore zcore age S J patch").split()
    z = {name: [F(0)]*(count+1) for name in names}
    z["S"][0] = S

    def convolve(left, right, n):
        return sum(comb(n, j)*left[j]*right[n-j] for j in range(n+1))

    def product(left, right, n):
        return convolve(z[left], z[right], n)

    # Test that higher incident derivatives can vary freely.
    wave = [F(0), incident]+[F((-1)**j*j, 7) for j in range(2, count+1)]
    # Derivatives of r and 1/r in the core optical coordinate x.
    r, inv = [e], [1/e]
    for n in range(count):
        r.append((int(n == 0)+convolve(r, r, n))/A)
        inv.append(-(int(n == 0)+convolve(inv, inv, n))/A)
    potential = [((L+F(3, 4))*(int(n == 0)+convolve(inv, inv, n))
                  -(int(n == 0)+convolve(r, r, n))/4)/A**2
                 for n in range(count)]

    # H_(i,j) means i eta and j zeta derivatives at the corner.
    # 4 H_eta,zeta = -V((eta-zeta)/2) H, H(0,zeta)=0, H(t,t)=E(t).
    H = {(0, j): F(0) for j in range(count+2)}
    for n in range(count+1):
        H[n, 0] = z["E"][n] - sum(comb(n, i)*H[i, n-i] for i in range(n))
        for i in range(1, n+1):
            j = n+1-i
            H[i, j] = -sum(
                comb(i-1, k)*comb(j-1, l)*(-1)**l*potential[k+l]
                *H[i-1-k, j-1-l]/2**(k+l)
                for k in range(i) for l in range(j)
            )/4

        # H_x-H_t = -2 H_zeta = lambda p-c E/2 at the boundary.
        dzeta = sum(comb(n, i)*H[i, n-i+1] for i in range(n+1))
        entry = {key: row[n] for key, row in z.items()}
        E, m = entry["E"], entry["m"]
        p = z["p"][n] = (c*E/2-2*dzeta)/lam
        M = z["M"][n] = (m+p)/2
        P = z["P"][n] = (p-m)/2
        K = z["K"][n] = -(entry["kappa"]+3*M/2)/D
        Z = z["Z"][n] = -(entry["theta"]+3*c*entry["b"]-3*P/2)/D
        wcore = z["wcore"][n] = wave[n]-18*product("S", "K", n)-24*product("S", "Z", n)
        if n:
            prev = n-1
            z["zcore"][prev] = F(3, 2)/D*(
                z["E"][prev]+(3*c-2*a)*z["M"][prev]+2*d*z["P"][prev]-2*p)
        drive = z["Fdrive"][n] = gain*entry["y"]
        age = z["age"][n] = entry["q"]+g*entry["clock"]-8*product("S", "clock", n)
        # Exact derivative of J at equal age and the material-area factor.
        local = g*age-16*product("S", "age", n)+drive
        if n == 0:
            power, patch = [], []
        power.append(local)
        patch.append(local-g*entry["nu"]+8*product("S", "nu", n))
        z["J"][n] = convolve(z["S"], power, n)
        z["patch"][n] = convolve(z["S"], patch, n)
        if n == count:
            break

        z["S"][n+1] = 8*product("S", "S", n)-g*entry["S"]
        z["m"][n+1] = D*wcore/3-E/2-(5*c-4*a)*m/4-c*p/4
        z["E"][n+1] = -lam*P
        z["b"][n+1] = drive-entry["kappa"]-d*entry["q"]/2+M
        z["kappa"][n+1] = -lam*entry["b"]-d*entry["theta"]
        z["theta"][n+1] = lam*entry["q"]/2+(3*c+a)*entry["kappa"]-3*c*drive+E
        z["q"][n+1] = (-2*entry["theta"]+g*entry["q"]/2
                       +4*product("S", "q", n)-drive)
        z["nu"][n+1] = -entry["theta"]
        z["clock"][n+1] = -entry["q"]/2
        z["y"][n+1] = rate*(entry["nu"]/4-entry["y"])

    def leading(name, n, value):
        assert all(isinstance(t, F) for t in z[name][:n+1])
        assert not any(z[name][:n]) and z[name][n] == value, (name, n, z[name])

    C = lam*D*incident/6
    leading("wcore", 1, incident)
    assert z["wcore"][2]-wave[2] == 21*S*incident/2
    leading("zcore", 3, 3*c*c*incident/16)
    assert z["zcore"][2]+18*product("S", "K", 2)-24*product("S", "Z", 2) == 3*S*incident/2
    leading("K", 2, -incident/4)
    leading("Z", 2, -incident/4)
    leading("M", 2, D*incident/6)
    leading("P", 2, -D*incident/6)
    leading("E", 3, C)
    leading("kappa", 4, -C)
    leading("theta", 4, C)
    leading("nu", 5, -C)
    leading("age", 5, -2*C)
    leading("clock", 6, C)
    leading("Fdrive", 6, -rate*gain*C/4)
    leading("J", 5, -2*S*(g-16*S)*C)
    leading("patch", 5, -S*(g-24*S)*C)
    assert z["age"][6]-2*z["nu"][6] == -16*S*C
    if 16*S == g:
        assert z["J"][6] == -S*C*(192*S*(g-8*S)+rate*gain/4)
    if 24*S == g:
        assert z["patch"][6] == -S*C*(128*S**2+144*S*(g-8*S)+rate*gain/4)


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cases = 0
    for e, A in ((F(3, 4), F(5, 4)), (F(4, 3), F(5, 3)), (F(12, 5), F(13, 5))):
        g = 3*A/e-e/A
        for ell in (2, 3, 7):
            for S in (g/16, g/24, g/19):
                for incident, rate, gain in (
                        (F(-7, 3), F(2), F(1, 3)),
                        (F(1), F(1, 5), F(0)),
                        (F(0), F(7, 2), F(5, 4))):
                    exact(e, A, ell, S, incident, rate, gain)
                    cases += 1
    print("Exact Taylor checks passed:", cases)

    # Incident slope and time from the leading-return calculation.
    e, t, incident = 1.8, .5049094070254845, -.0258873914539123
    A = sqrt(1+e*e)
    g = 3*A/e-e/A
    S0 = (A-sqrt(A*A-8/e**2))/(2*e)
    S = g/(8+(g/S0-8)*exp(g*t))
    C = (8/e**2)*(5/e**2)*incident/6
    print("Quadrupole at unit initial drive and unit gain and rate")
    print("Source density, g", S, g)
    print("Fifth derivatives, density and local power", -2*S*C, -2*S*(g-16*S)*C)
    print("Fifth derivative per material patch", -S*(g-24*S)*C)
    print("Sixth derivative of marker response", -C/4)
    assert 0.049 < (g-24*S)/(2*(g-16*S)) < 0.050


if __name__ == "__main__":
    check()

"""Parent and pair amplitudes with explicit interaction energy and work.
Use OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B evolution.py.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
from scipy.sparse import diags, csr_matrix
from scipy.sparse.linalg import expm_multiply

E = .5
Q = E * np.sqrt(.9996)
U = 2*np.expm1(.0005)/(20*5.1e-7)


def integrate(n, cutoff, strength, driven, omega=0.):
    # Gap d=s-Q on two equal panels, carrier E+omega removed throughout.
    x, w = roots_legendre(n)
    gap = np.r_[1+x, 3+x]*(cutoff/4)
    wgt = np.tile(w*cutoff/4, 2)
    s = Q+gap
    detune = gap-(E-Q)-omega
    form = np.cos(np.maximum(gap/cutoff-.5, 0.)*np.pi)**2
    v = strength * np.sqrt(wgt*(s+Q)/(E+Q)/(2*np.pi))*form
    initial = np.zeros(len(s)+2, complex)
    initial[0] = 1.
    def rhs(t, y):
        a, c = y[0], y[1:-1]
        if driven:
            pulse = np.sin(np.pi*t/U)**2
            slope = np.pi/U*np.sin(2*np.pi*t/U)
        else:
            pulse, slope = 1., 0.
        out = np.empty_like(y)
        source = v@c
        out[0] = -1j*pulse*source
        out[1:-1] = -1j*(detune*c+pulse*v*a)
        out[-1] = 2*slope*(a.conjugate()*source).real
        return out

    result = solve_ivp(rhs, (0., U), initial, t_eval=np.linspace(0., U, 257),
                       method="DOP853", rtol=5e-11, atol=5e-14)
    assert result.success
    a, c = result.y[0], result.y[1:-1]
    pulse = np.sin(np.pi*result.t/U)**2 if driven else 1.
    work = result.y[-1].real
    free = detune @ np.abs(c)**2
    interaction = 2*pulse*(a.conj()*(v@c)).real
    probs = np.sum(np.abs(c)**2, axis=0)
    err = np.max(np.abs(free+interaction-work))
    assert np.max(np.abs(probs+np.abs(a)**2-1)) < 2e-11
    assert err < 1e-11
    if not driven:
        h = diags(np.r_[0.,detune]).tocsr()
        arrow = csr_matrix((v, (np.zeros(len(v),int), np.arange(len(v))+1)), shape=h.shape)
        matrix = h+arrow+arrow.T
        last = expm_multiply((-1j*U)*matrix, initial[:-1])
        assert abs(last-result.y[:-1,-1]).max() < 5e-10
    num = probs[-1]
    if driven:
        interaction[-1] = 0.0  # b(U)=0 analytically.
    z = detune*U/(2*np.pi)
    first = np.sinc(z)**2 * (v*U)**2
    if driven:
        # Evaluate the removable singularities at z = +/- 1.
        mag = np.abs(z)
        small = mag <= .5
        amp = np.empty_like(mag)
        amp[small] = np.sinc(mag[small])/(1-mag[small]**2)
        amp[~small] = np.sinc(1-mag[~small])/(mag[~small]*(1+mag[~small]))
        first = (v*U*amp/2)**2
    return np.array([num, free[-1]/num, interaction[-1]/num, work[-1]/num,
                     num/first.sum(), first@detune/first.sum(), err])


HEADER = "mode,cutoff,strength,probability,free,interaction,work,ratio,first_shift".split(",")


def reproduce():
    rows = []
    for upper in [1, 2, 4]:
        for switch in [False, True]:
            for g in [.005, .015]:
                a = integrate(112, upper, g, switch)
                b = integrate(176, upper, g, switch)
                assert abs(a[:-1]-b[:-1]).max() < 1e-8
                row = ["pulse" if switch else "constant", str(upper), f"{g:.3f}"]
                rows.append(row + [f"{v:.10g}" for v in b[:-1]])
                print(*row, *b)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    import sys
    rows = reproduce()
    if sys.argv[1:] == ["--write"]:
        with Path(__file__).with_name("release.csv").open("w", newline="") as dest:
            writer = csv.writer(dest, lineterminator="\n")
            writer.writerows([HEADER, *rows])

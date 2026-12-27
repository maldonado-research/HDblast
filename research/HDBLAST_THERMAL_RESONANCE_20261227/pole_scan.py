"""Frozen thermal test of the constant-power two-port control. Python 3.12 and NumPy.

Every scalar mode at one direction in a class sees the same pole center.
Power fractions refer to the full retained input of that class at that direction.
The grid scan locates promising centers. The all-centers bound uses no scan.
"""
from math import ceil, pi, sqrt
import numpy as np

if not __debug__:
    raise SystemExit("Run with assertions enabled")

TEMP = 1_350_000.
BAND = 80_000.
LIMIT = 22_560_000.
RETURN = pi/BAND
u = 1/sqrt(5)
b = 2*u
m = 1.
a = m/(2*u)-u
r = sqrt(a*a+b*b-1)
c = (a*r+b)/(1+r*r)
d = (a-b*r)/(1+r*r)
assert abs(c*c+d*d-1) < 1e-15 and abs(d*d-.032) < 1e-15


def spectrum(q, low, parity):
    h = 1/(1.8*TEMP*q**(1/3))
    n = np.arange(2, ceil(LIMIT/(TEMP*h))+2, dtype=np.float64)
    w = TEMP*h*np.sqrt(n*n-1)
    keep = (w >= low) & (w <= LIMIT) & ((w//BAND)%2 == parity)
    x = w[keep]/TEMP
    weight = h**3 * (n[keep]*x)**2 / np.expm1(x)
    assert weight.sum() > 11.5 and np.max(weight)/h < 5
    return w[keep], weight/weight.sum()


def peak(w, weight, T, step):
    # Linearly share input power between adjacent bins. Pad for linear
    # convolution, then scan 0..LIMIT. Only a real Lorentzian is required.
    last = int(LIMIT/step)
    assert last*step == LIMIT
    size = 1 << (2*last).bit_length()
    i = np.floor(w/step).astype(np.int64)
    frac = w/step-i
    mass = (np.bincount(i, weight*(1-frac), minlength=size) +
            np.bincount(i+1, weight*frac, minlength=size))
    assert abs(mass.sum()-1) < 2e-14
    k = np.arange(size, dtype=np.float64)
    kernel = 1/(1+(2*T*step*np.minimum(k,size-k))**2)
    grid = np.fft.irfft(np.fft.rfft(kernel)*np.fft.rfft(mass))[:last+1]
    j = np.argmax(grid)
    center = j*step
    exact_grid_sum = np.sum(weight/(1+(2*T*(w-center))**2))
    assert abs(grid[j]/exact_grid_sum-1) < (2*T*step)**2
    return center, exact_grid_sum


def fields(w, weight, T, center):
    z = 1/(2*T)+1j*(w-center)
    H = 1/(2*T*z)
    mean = np.sum(weight*H)
    A = np.sum(weight*abs(H)**2)
    assert abs(A-mean.real) < 1e-14
    assert A < 5*(.0005+pi/(2*T*680000))/11.5
    # Evaluate the unrotated state, then both outputs independently.
    state = u/(T*z)
    back, front = 1-u*state, -b*state
    returned = c*back+d*front
    sent = -d*back+c*front
    assert np.max(abs(abs(returned)**2+abs(sent)**2-1)) < 3e-15
    D = d*d
    E = np.sum(weight*abs(sent+d)**2)
    cross = np.sum(weight*(-d)*(sent+d))
    corr = cross/sqrt(D*E)
    J = np.sum(weight*abs(sent)**2)
    R = np.sum(weight*abs(returned)**2)
    B = T*np.sum(weight*abs(state)**2)
    assert abs(J+R-1) < 3e-15 and abs(J-D-E-2*cross.real) < 1e-14
    assert abs(J-(.032+.768*A)) < 1e-14 and abs(corr.real-sqrt(A)) < 1e-14
    assert abs(E-.512*A) < 1e-14 and abs(B/T-.8*A) < 1e-14
    # A constant phase on the first intermediate port preserves unitarity.
    phase = np.angle(mean-.4*A)
    J_best = np.sum(weight*abs(-d*np.exp(1j*phase)*back+c*front)**2)
    assert abs(J_best-(.032+.59904*A+.2816*abs(mean-.4*A))) < 1e-14
    assert J_best <= .032+.59904*A+.2816*sqrt(A*(1-.64*A))+1e-14
    return A, J, R, corr, J_best, B


def echo(w, weight, T, center):
    # H is the integral of exp(-zt)/(2T) from zero to infinity.
    # Isolate the contribution around the first thermal return.
    z = 1/(2*T)+1j*(w-center)
    H = 1/(2*T*z)
    g = np.sum(weight*np.exp(1j*w*RETURN))
    aligned = np.exp(1j*center*RETURN)*g.conjugate()
    assert .63 < abs(g) < .65 and abs(g.real) < .002
    assert aligned.real > .63
    start, end = RETURN-10/TEMP, RETURN+10/TEMP
    first = np.sum(weight*H*(np.exp(-z*start)-np.exp(-z*end)))
    total = np.sum(weight*H)
    assert abs(first) < .003 and abs(total) < .005
    return g, aligned.real, first.real, total.real


def run():
    print("All power fractions use the entire retained class as denominator.")
    print("Direct power fraction", d*d, "First return", RETURN)
    for q in (1.1e-8, 3.2e-5):
        for low in (136000, 680000):
            for parity,T in enumerate((.00016,.00032)):
                w, weight = spectrum(q, low, parity)
                coarse = peak(w, weight, T, 100.)
                center, approx = peak(w, weight, T, 50.)
                A, J, R, corr, best, B = fields(w, weight, T, center)
                assert abs(A/approx-1) < 1e-12
                assert abs(A/coarse[1]-1) < .002
                # Center the pole on a retained band near the spectral peak.
                mid = (66.5+parity)*BAND
                g, aligned, first, all_times = echo(w, weight, T, mid)
                print(f"q={q:g} cutoff={low} T={T} modes={w.size}")
                print(f"  center={center:g} A={A:.9g} sent={J:.9g} returned={R:.9g} "
                      f"corr={corr:.7g} phase_best_here={best:.9g} B/X={B:.7g}")
                print(f"  center={mid:g} g={g:.7g} aligned={aligned:.8g} "
                      f"first_window={first:.9g} all_times={all_times:.9g}")


if __name__ == '__main__':
    run()

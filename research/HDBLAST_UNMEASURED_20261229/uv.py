"""All-mode quartic switch certificates. Python 3 standard library, see uv.md."""
import csv
import io
import sys
from fractions import Fraction as F
from math import factorial, floor, ceil
from pathlib import Path

# Exact decimal widths, candidate strict lower bounds for P4 and W4.
CASES = [
    ("0.36", 388, 15223),
    ("0.35047", 471, 18748),
    ("0.30", 1390, 60043),
    ("0.25", 4524, 217798),
    ("0.20", 17405, 970362),
    ("0.15", 88736, 6073278),
    ("0.10", 778193, 71835603),
]
D, Q, M, K = 10**50, 10**20, 96, 20000


def c8(m, r):
    """Eight times the inclusive squared matrix element at energy 2m."""
    if r == 1:
        return m**4 - m*m
    assert r == 4
    if m < 9:
        return 48 if m == 8 else 0
    return m**4 - 145*m*m + 336*m + 2592


def check_spectrum():
    # Direct ordered quadruples, counting the common intermediate spins.
    for m in range(1, 33):
        for r in (1, 4):
            count = 0
            for a in range(r, 2*m-3*r+1):
                for b in range(r, 2*m-a-2*r+1):
                    for c in range(r, 2*m-a-b-r+1):
                        d = 2*m-a-b-c
                        count += max(0, min(a+b, c+d)-max(abs(a-b), abs(c-d)))//2
            assert 12*count == c8(m, r)


def atan_inv(k, n):
    return sum(F((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(n))


# Machin's formula, alternating enclosures.
PI_LO = 16*atan_inv(5, 20) - 4*atan_inv(239, 21)
PI_HI = 16*atan_inv(5, 21) - 4*atan_inv(239, 20)


def phases(t):
    """Integer (cos,sin) pairs divided by D, error <=10m/D at m>=1."""
    assert F(1, 10) <= t <= F(9, 25) and t**51 * D < factorial(51)
    def series(j):
        return floor(D*sum((-1)**(i//2)*t**i/factorial(i) for i in range(j, 51, 2)))
    a, b = series(0), series(1)
    x, y = D, 0
    out = [(x, y)]
    for _ in range(K):
        x, y = (x*a-y*b)//D, (y*a+x*b)//D
        out.append((x, y))
    return out


def positive_definite(a):
    """Schur elimination of the upper triangle, rounding down in quadratic form."""
    for i, row in enumerate(a):
        pivot = row[i]
        assert pivot > 0, (i, pivot)
        for j in range(i+1, M):
            for k in range(j, M):
                a[j][k] += (-row[j]*row[k])//pivot
            a[j][j] -= M-i-1


def certify(t, ph, p, bound):
    def q(i):
        return F((2*i)**p*c8(i, 4), 8*i**4)
    c = q(M)
    v = [F(1)] + [F(ph[i][1], D)/(i*t) for i in range(1, 2*M)]
    diagonal = [PI_LO*c/(32*bound)]
    for i in range(1, M):
        assert q(i) < c
        diagonal.append(PI_LO/(2*(1-q(i)/c)))

    def gram(i, j):
        if not j:
            return t**5/720
        if not i:
            return t**3/4*(v[j]/3 + (F(ph[j][0], D)-v[j])/(j*t)**2)
        return t*((v[i+j]+v[j-i])/2-v[i]*v[j])

    a = [[0]*M for _ in range(M)]
    for i in range(M):
        for j in range(i, M):
            a[i][j] = floor(Q*((diagonal[i] if i == j else 0) - gram(i, j)))
        a[i][i] -= 2*M
    positive_definite(a)


def derivative_norm(order):
    a = [0, 0, 0, 140, -420, 420, -140]
    for _ in range(order):
        a = [i*a[i] for i in range(1, len(a))]
    return sum(F(x*y, i+j+1) for i, x in enumerate(a) for j, y in enumerate(a))


def example(t, ph):
    # Beta(4,4) switch. Fourier amplitudes enclosed to +/- 2/Q.
    low, high = [0]*4, [0]*4
    b = t.denominator
    for m in range(1, K+1):
        x, y = ph[m]
        a = m*t.numerator
        top = (15*b**3-6*a*a*b)*y + (a**3-15*a*b*b)*x
        amp = abs((105*Q*b**4*top)//(D*a**7))
        lo, hi = max(0, amp-2)**2, (amp+2)**2
        full, four = c8(m, 1), c8(m, 4)
        for j, w in enumerate((full, 2*m*full, four, 2*m*four)):
            low[j] += w*lo
            high[j] += w*hi
    assert K*t >= 10
    tails = (210**2/(24*t**8*K**3), 210**2/(16*t**8*K**2))
    terms = [(F(low[j], 8*Q**2), F(high[j], 8*Q**2)+tails[j % 2]) for j in range(4)]
    # Independent full-vacuum probability from Parseval in real time.
    coeff = (derivative_norm(2)/t**5 - 4*derivative_norm(1)/t**3)/256
    assert terms[0][0] <= PI_LO*coeff <= PI_HI*coeff <= terms[0][1]
    return terms


def decimal3(n):
    return f"{n//1000}.{n%1000:03d}"


def report():
    check_spectrum()
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["T", "strict_lower_P4", "strict_lower_W4"] +
               [f"beta_{s}_{end}" for s in ("P1", "W1", "P4", "W4") for end in ("lo", "hi")])
    for width, prob, energy in CASES:
        t = F(width)
        ph = phases(t)
        certify(t, ph, 0, prob)
        certify(t, ph, 1, energy)
        row = [width, prob, energy]
        for lo, hi in example(t, ph):
            row.extend([decimal3(floor(1000*lo)), decimal3(ceil(1000*hi))])
        w.writerow(row)
    return buf.getvalue()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Run python3 uv.py [--write] with assertions enabled")
    data = report()
    path = Path(__file__).with_suffix(".csv")
    if sys.argv[1:]:
        path.write_bytes(data.encode("ascii"))
    assert path.read_text(encoding="ascii") == data
    print(data, end="")

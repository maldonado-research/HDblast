"""Tail enclosures for the matched timing packets. See bins.md."""
import argparse
import csv
from math import floor, log10
from pathlib import Path
from mpmath import iv, mp

mp.dps = 80
iv.dps = 90
F = iv.mpf
pm = F([-1, 1])
pi = iv.pi
m, q, v = F(21)/25, 8, iv.sqrt(F(2499)/2500)
r, h, eta = F(21)/50, F(83)/200, F(1)/10**8
a, b = r-h, r+h
# Outer bounds proved by HDBLAST_TIMING_20261215/certificate.py.
A = F(['28.28', '28.33'])
C = F(['1.1644', '1.1646'])
P = F(['6.515', '6.530'])
CUTS = ('1', '1.055', '1.100', '1.101', '1.188', '1.20', '1.2785', '1.2795',
        '1.35', '1.366', '1.374', '1.42', '1.4845', '1.4855', '1.50', '1.557',
        '1.60', '1.6905', '1.6915', '1.70', '1.728', '1.74', '1.7935', '1.82', '1.83')
EVENT = ('1.055', '1.188', '1.366', '1.557', '1.728')


def legendre(n, x):
    u, w = F(0), F(1)
    for k in range(1, n+1):
        u, w = w, ((2*k-1)*x*w-(k-1)*u)/k
    return w, u


def gauss(n):
    nodes = []
    last = F(-1)
    for guess in mp.gauss_quadrature(n, 'legendre')[0]:
        p = F(str(guess))
        lo, hi = p-F('1e-54'), p+F('1e-54')
        assert last < lo and hi < 1
        assert legendre(n, lo)[0] * legendre(n, hi)[0] < 0
        x = F([lo.a, hi.b])
        w = 2*(1-x*x)/(n*legendre(n, x)[1])**2
        assert 0 < w < 1
        nodes.append((x, w))
        last = hi
    return nodes


def moments(s, grid):
    # x measures initial energy. z is signed final momentum divided by
    # its kinematic limit within the bin. The sharp edge is at |z|=1.
    out = [F(0) for _ in range(4)]
    c = q*iv.sqrt(2*m)/2
    panels = 2 if 1 < s < F('1.08') else 1
    outer = [((t+1+2*j)/panels-1, w/panels)
             for j in range(panels) for t, w in grid]
    for t, wt in outer:
        if s == 0 or s == 1:
            radius = (iv.sqrt(b)-iv.sqrt(a))/2
            root_y = iv.sqrt(a)+radius*(1+t)
            y = root_y**2
            E = 1+y-s
            root_E = root_y if s == 1 else iv.sqrt(E)
            jac = 2*radius*root_y/h
        else:
            assert F('1.05399') < s < 1+b
            extremum = 1+b-s
            alpha = (1+t)/2
            root_E = iv.sqrt(extremum)*alpha
            E = extremum*alpha**2
            y = s-1+E
            root_y = iv.sqrt(y)
            jac = extremum*alpha/h
        x = (y-r)/h
        total = F(0)
        for z, wz in grid:
            S = 1+y-E*z*z
            arg = c*(root_y-root_E*z)
            denom = 2*arg*(1-(arg/pi)**2)
            assert abs(denom) > 0
            W = iv.sin(arg)/denom
            total += wz*(S+v)*W**2
        common = m*q*q/(2*pi)*root_E/root_y*jac*wt*(1-x*x)**2*total
        for j, poly in enumerate((1, x*x, x**3-x/3, x**5-5*x/33)):
            out[j] += common*poly
    err = 64*iv.exp(50)/2**(2*len(grid))
    assert err < F('1e-15')
    return [item+pm*panels*err for item in out]


def remainders(s, cells=256):
    # The parent propagator still sees the entire open and closed spectra.
    # Restrict the probability norm to the chosen final energies only.
    low = F(-1) if s == 0 or s == 1 else (s-1-r)/h
    width = (1-low)/cells
    even, odd = F(0), F(0)
    for j in range(cells):
        x = low + F([j, j+1])*width
        y = r+h*x
        D = 1+y
        u = iv.sqrt(2*y/m)
        Y = iv.sqrt(2*m*D)*(2*D/3+v)/(2*pi)
        R = iv.sqrt(2*m*(4-D))*(D+v+(4-D)/3)/(2*pi)
        norm = eta*q*q*(Y+R)/(4*u)
        assert 0 < norm < F('.00002')
        # E = D-s. Evaluate it by distance from the lower endpoint
        # to keep its lower bound nonnegative at the first cell.
        E = D-s if s == 0 or s == 1 else (1+b-s)*F([j, j+1])/cells
        speed = F(1) if s == 1 else iv.sqrt(E/y)
        Ybin_over_u = m*speed*(D+v-E/3)/(2*pi)
        err = q*q/2*Ybin_over_u*((1-norm)**(-2)-1)
        weight = width*(1-x*x)**2*err
        H = x**3-x/3-C*(x**5-5*x/33)
        even += weight*(1+A*x*x)
        odd += weight*20*abs(H)
    return even, odd


def bounds(raw, full):
    I0, I2, I3, I5, even_err, odd_err = raw
    # At fixed C the count is affine in 1/Z, so it suffices to
    # enclose both endpoints in A. Retain cancellation in the contrast.
    results = []
    for a0 in (A.a, A.b):
        Z = F(16)/15+16*a0/105
        even = (I0+a0*I2+pm*even_err)/Z
        odd = (20*(I3-C*I5)+pm*odd_err)/Z
        # Reuse the full-spectrum even count at this endpoint in A.
        # The exact common yield equals the even count for the true A,C.
        denom = (full[0]+a0*full[1]+pm*full[4])/Z
        assert P.a < denom < P.b
        plus, minus = even+odd, even-odd
        delta = -2*odd
        assert plus > 0 and minus > 0
        results.append([plus, minus, delta, 10**6*delta/denom, 1-delta/minus,
                        plus/denom, minus/denom])
    return [F([min(x.a,y.a), max(x.b,y.b)]) for x,y in zip(*results)]


def combine(records):
    # A union of three disjoint intervals. Keep common A and C until
    # after summing the signed moments. All remainder radii add.
    raw = [F(0) for _ in range(6)]
    for i, key in enumerate(EVENT):
        for k, item in enumerate(records[key]):
            raw[k] += (-1)**i*item if k < 4 else item
    return raw


FIELDS = ('plus_per_eta', 'minus_per_eta', 'difference_per_eta', 'difference_ppm',
          'plus_over_minus', 'conditional_plus', 'conditional_minus')


def enclose(value):
    # Floating point proposes compact decimal strings. The interval comparisons
    # below are required even when the proposed strings look correct.
    from decimal import Decimal
    def end(x, direction):
        x = float(x)
        places = 8-floor(log10(abs(x)))
        mantissa = floor(x*10**places)+(1 if direction > 0 else 0)
        return str(Decimal(mantissa).scaleb(-places))
    lo, hi = end(value.a, -1), end(value.b, 1)
    assert F(lo) < value < F(hi)
    return lo, hi


def verify_claims(results):
    for left, right in [('1.100', '1.101'), ('1.2785', '1.2795'),
                        ('1.4845', '1.4855'), ('1.6905', '1.6915')]:
        assert results[left][2]*results[right][2] < 0
    for key, limits in {
        '1.7935': ('0.00003673976', '0.00003676293', '0.00004743216', '0.00004743990'),
        '1.374': ('0.0970220', '0.0970245', '0.1008415', '0.1008483'),
        'B': ('0.3095982', '0.3096190', '0.3218496', '0.3218580')
    }.items():
        a0, a1, b0, b1 = map(F, limits)
        assert a0 < results[key][5] < a1
        assert b0 < results[key][6] < b1
    assert F("0.000239620") < results["1.7935"][0] < F("0.000239780")
    assert F("0.000309350") < results["1.7935"][1] < F("0.000309420")
    assert F('.77449') < results['1.7935'][4] < F('.77502')
    assert F('12234.7') < results['B'][3] < F('12255.7')
    for entry in results.values():
        assert abs(entry[2]) > 0
        assert 0 < entry[5] < 1 and 0 < entry[6] < 1


def robust(grid, full):
    # Erode the acceptance set by 0.001 for the minus lower bound.
    # Dilate it by the same amount for the plus upper bound.
    from decimal import Decimal
    limits = []
    for direction, column in [(-1, 5), (1, 6)]:
        shifted = {}
        for i, key in enumerate(EVENT):
            s = F(str(Decimal(key)+direction*(-1)**i*Decimal('0.001')))
            shifted[key] = moments(s, grid)+list(remainders(s))
        limits.append(bounds(combine(shifted), full)[column])
    upper, lower = limits
    print('Dilated plus', enclose(upper))
    print('Eroded minus', enclose(lower))
    print('Contrast lower bound from these two sets', enclose(lower-upper))
    assert upper < F("0.31372585")
    assert lower > F("0.31772953")
    assert lower-upper > F("0.00400368")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate bins.csv')
    args = parser.parse_args()
    grid = gauss(64)
    raw = {}
    for cut in ('0',)+CUTS:
        s = F(cut)
        raw[cut] = moments(s, grid)+list(remainders(s))
    raw['B'] = combine(raw)
    results = {cut: bounds(raw[cut], raw['0']) for cut in CUTS+('B',)}
    verify_claims(results)
    robust(grid, raw["0"])
    columns = ['cut']+[f'{field}_{end}' for field in FIELDS for end in ('lo','hi')]
    path = Path(__file__).with_name('bins.csv')
    if args.write:
        with path.open('w', newline='') as handle:
            writer = csv.writer(handle, lineterminator='\n')
            writer.writerow(columns)
            for cut, row in results.items():
                writer.writerow([cut]+[x for val in row for x in enclose(val)])
    with path.open(newline='') as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames == columns
        for (cut, row), given in zip(results.items(), reader, strict=True):
            assert given['cut'] == cut
            for field, value in zip(FIELDS, row, strict=True):
                lo = F(given[field+'_lo'])
                hi = F(given[field+'_hi'])
                assert lo < value < hi
                assert value.a-lo < abs(value.a)*F('1.1e-8')
                assert hi-value.b < abs(value.b)*F('1.1e-8')
            print(cut, given['difference_ppm_lo'], given['difference_ppm_hi'])
    print('Verified 25 signed tail differences and the three-interval event B.')


if __name__ == '__main__':
    main()

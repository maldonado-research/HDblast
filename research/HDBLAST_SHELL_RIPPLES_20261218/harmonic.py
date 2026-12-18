"""Exact local checks for a bent sheet in five-dimensional harmonic gauge.

Run python3 -I -B harmonic.py with the Python standard library.
The flat reduced equation is Box hbar = -12 T. The normal points toward
increasing x and [f] = f(0+) - f(0-). Set displacement and wave number to
one. Keep the Hessian of the bend and the first derivatives of the metric.
These checks do not construct a global bulk eigenmode.

For exp(st+i y), strip one i per lower y index. The tangential metric then
has diagonal (-1,-1,1,1) and the stripped derivative is (s,1,0,0).
Write q = sqrt(1+s^2). Store q times each mixed field and q times each
first derivative contribution to curvature. This keeps even s=1 rational.
"""
from fractions import Fraction as F


I = range(4)  # t, y, z, w
G = (-1, -1, 1, 1)


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def tensor(entry):
    return tuple(tuple(entry(a, b) for b in I) for a in I)


def trace(M):
    return sum(G[a]*M[a][a] for a in I)


def shear(M):
    # Physical yy minus zz, restoring i^2 on the yy component.
    return -M[1][1]-M[2][2]


def test(s, density, p):
    d = (s, 1, 0, 0)
    q2 = 1+s*s
    S = (density, -p, p, p)
    j = tuple(S[a]*G[a]*d[a] for a in I)
    residual = density*s*s-p
    check(sum(G[a]*d[a]**2 for a in I) == -q2, 'bulk wave symbol')
    check(sum(G[a]*d[a]*j[a] for a in I) == residual, 'source divergence')

    def contract(M):
        return sum(S[a]*M[a][a] for a in I)

    # A[n] = hbar_ab, B[n] = q hbar_ax, C[n] = hbar_xx at x=0 on side n.
    # The normal derivative multiplies each amplitude by -n q.
    # Decay and the delta-prime and delta sources fix the two amplitudes.
    A, B, C, h, H = {}, {}, {}, {}, {}
    for n in (-1, 1):
        A[n] = tensor(lambda a, b: 6*n*S[a] if a == b else F(0))
        B[n] = tuple(6*t for t in j)
        C[n] = F(0)
        for a in I:
            div = sum(G[b]*d[b]*A[n][a][b] for b in I)-n*B[n][a]
            check(div == 0, 'tangential harmonic constraint')
        normal = sum(G[a]*d[a]*B[n][a] for a in I)-n*q2*C[n]
        check(normal == 6*residual, 'scaled normal harmonic constraint')

        # Invert trace reversal in five dimensions. The mixed fields
        # are unchanged, and the metric perturbation h_xx is -tr(hbar)/3.
        shift = -(trace(A[n])+C[n])/3
        hxx = C[n]+shift
        h[n] = tensor(lambda a, b: A[n][a][b]+(G[a]*shift if a == b else 0))
        check((trace(h[n])+hxx)/2 == shift, 'five-dimensional trace reversal')
        H[n] = tensor(lambda a, b: (-n*q2*h[n][a][b]
                                    -d[a]*B[n][b]-d[b]*B[n][a])/2)

    # The delta-prime coefficient is the jump of the field. The delta
    # coefficient is the jump of its normal derivative. Continuity of
    # hbar_xA also removes any delta term in the harmonic constraints.
    check(C[1] == C[-1] and C[1]+C[-1] == 0, 'xx field and derivative jumps')
    stress_trace = -density+3*p
    for a in I:
        check(B[1][a] == B[-1][a], 'mixed field continuity')
        check(-B[1][a]-B[-1][a] == -12*j[a], 'mixed derivative jump')
        for b in I:
            Sab = S[a] if a == b else 0
            gab = G[a] if a == b else 0
            check(A[1][a][b]-A[-1][a][b] == 12*Sab, 'tangential field jump')
            check(A[1][a][b]+A[-1][a][b] == 0, 'tangential derivative jump')
            jump_K = -6*(Sab-gab*stress_trace/3)
            check(h[1][a][b]-h[-1][a][b]+2*jump_K == 0, 'induced metric')

    # delta K_ab = bend_ab + H_ab/q at the retained derivative orders.
    # The Hessian is common. Equality of H also gives equality after
    # subtracting the tangential trace times the metric in the Israel jump.
    bend = tensor(lambda a, b: -F(d[a])*d[b])
    check(H[1] == H[-1], 'derivative Israel jump')
    check(contract(bend) == -residual, 'bend contraction')
    correction = (contract(H[1])+contract(H[-1]))/2
    check(correction == -2*q2*density**2+6*(density-p)*residual,
          'scaled mean contraction')
    check(shear(bend) == 1 and shear(H[1]) == 6*p, 'spatial shear')
    return normal, correction, shear(H[1])


def main():
    print('s  density  p  q*normal_divergence  q*metric_contraction  q*metric_shear')
    for s, density in ((F(3, 4), F(1)), (F(5, 12), F(2, 3)), (F(1), F(1, 5))):
        p = density*s*s
        values = test(s, density, p)
        check(values[0] == 0 and values[1] < 0 and values[2] > 0, 'on shell')
        print(s, density, p, *values)
    print('Off-shell controls')
    for p in (F(1, 3), F(4, 5)):
        values = test(F(3, 4), F(1), p)
        check(values[0] != 0, 'off shell')
        print(F(3, 4), 1, p, *values)


if __name__ == '__main__':
    main()

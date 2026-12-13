"""Rational margins for refine.md, conditional on the finite history bounds."""
from fractions import Fraction as F


def need(condition, what):
    if not condition:
        raise ArithmeticError(what)


def main():
    T, B, lam = 20000, 5201360000, 452540941
    c, X, V, Y = map(F, ('5.65e-9','3.85e-18','4.5e-15','1.2e-15'))
    k, m, j, u, H = map(F, ('.005','.28','1.72','.0095','.00067'))
    # Proper-time scalar acceleration and conformal-time force derivative.
    need(F('63.6')*F(4,9) < 30, 'potential')
    need(F('2.001e-25')*B*X*V/F('.9999')**4 < F('1e-46'), 'scalar work')
    need(2*151*j+(151**2+3*H)*u+30+F('1e-46') < 800, 'acceleration')
    need(c*F('3.17e-18') < F('3e-26'), 'initial force')
    force = F('8.3e-23')
    need(F(B,lam**2)*(800+H*u)*X+(F('.11')+c)*c*V < force,
         'force derivative')
    # Primitive of the cosine response kernel.
    need(k/(4*m) < F('.005') and 1/(4*m*m)<F('3.2'), 'sine bounds')
    need(F(T,4)**5<F('2.718')**43, 'logarithm')
    need(4*F('.005')+k*F('3.2')*F('8.6') < F('.16'), 'integrated kernel')
    # Commute the two convolutions, then compare with the terminal energy.
    loss = F('.005')*F('3e-26')+F('.16')*force+F('.063')*F('9e-21')
    memory, primitive = F('7.5e-22'), F('3e-21')
    need(loss < (1-F('.04')-F('.18'))*memory, 'memory')
    need(memory+F('2.2e-21') < primitive, 'work primitive')
    need(2*primitive*(1/Y+V/Y**2) < F('.000024'), 'relative work')
    print('Checked memory <7.5e-22, work primitive <3e-21 and relative residual <0.000024.')


if __name__ == '__main__':
    main()

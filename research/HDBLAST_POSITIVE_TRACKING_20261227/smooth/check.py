"""Causal smoothing estimates in smooth.md. Exact rational tests."""
from fractions import Fraction as Q

delta = Q('1e-5')
tau = Q('.00016')
J = Q('.205')
b = Q('1.33')
k = Q('.3')/b
e2 = Q('3.6')
pi = Q(22,7)
L = Q('2.56')


def junction():
    assert Q('.3')/Q('2.06') > Q('.145')
    assert e2*J/b < Q('.56')
    # Absolute pressure and material derivative estimates, also across s=0.
    assert J*(1+2*k*(Q('.70')+e2*J/b+5*pi+Q('.0063'))) < Q('1.8')
    assert (Q('1.8')+J)/2 < Q('1.01')
    assert Q('1.01')/Q('.145') + Q('.56')*J < 8
    assert J*(5*pi+L) < 4
    assert Q('.56')*(Q('5e-6')+Q('1.5e-7')+tau*J/2)*delta < Q('2e-10')
    # Commutator of convolution and the nonlinear surface pressure.
    err = k*(16*J+e2*(8/b+J*e2*J/b**2+8*J**2*delta/b))
    assert err < 6
    assert Q('1.8')+2*delta*(Q('.56')*Q('1.01')+6*J) < Q('1.801')
    # Early sign and later power.
    assert Q('.145')*(15*(1-Q('.0071'))-Q('.70')-Q('.0063')) > 2
    assert -2*(1-Q('.56')*delta)+6*delta < 0
    assert (Q('.0341')*(1+Q('.56')*delta)+6*delta+tau*L/2+Q('.00254')
            < Q('.037')*(1-3*tau*L/2))
    print('Reserve margin > 1.49e-7, pressure rate < 1.801, entropy excess needed < 0.037')


def ports():
    # Compare thermal material at output age and each earlier age in the kernel.
    variation = J+Q('1.01')+Q('.56')*k*J+8*k*J*J*delta+tau*4
    assert variation < Q('1.4')
    lo = Q('.75')*Q('.064')-Q('1.4')*delta
    assert lo > Q('.68')**2*Q('.10278215')
    assert Q('.203') < Q('1.41')**2*Q('.10278215')
    assert Q('.441')*(1+Q('1.4')*delta/lo)**3 < Q('.442')
    assert 1-4*delta > Q('.9999')
    assert Q('.5')-5*pi*delta > Q('.49')
    total = 24*Q('.49')*(1-2*tau*L)*Q('.9999')/(2*Q('1.01'))
    assert total > Q('5.6')
    assert Q('1.25')+98*delta < Q('1.252')
    assert (1-Q(1,7**8))*(1-Q('.0121')*Q('1.252')/total)/16 > Q('.062')
    print('Demand < 44.2% per angle per class, entropy excess after 0.05 > 0.062')


def alignment():
    # Total variation of k' with k = 1/G' in the physical shape coordinate.
    assert (24**3)**2 < 21**2 * 120 * 36**2 * Q('1.2')**6
    speed = Q('.004')*(4*pi/Q('.124'))**2
    assert Q('.004')/Q('1.996') < Q('.045')**2
    assert 3*(Q('.09')*11+speed*Q('.045')) < 9
    assert 9/Q('.000199')+98*4 < 46000
    assert 2*103+4 <= 210
    second = 17 + 2*(3*4*103+46000+Q('1.25')) + 84*103**2
    assert second < 10**6
    variance = Q(1,12)-1/(2*pi*pi)
    assert variance < Q('.033')
    assert (1+4*delta) < Q('1.001')
    assert (1-L*delta)*Q('1.001') > 1
    error = Q('1.001')*variance*delta**2*(250000+L*105)
    assert error < Q('1e-6')
    print('Alignment error below 1 ppm, bound in ppm',float(error*10**6))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions')
    junction()
    ports()
    alignment()

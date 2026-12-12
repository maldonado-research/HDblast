"""Rational margins for endpoints.md and independent checks using finite spinor matrices."""
from fractions import Fraction as Q
from math import factorial
import numpy as np
from scipy.integrate import solve_ivp


def need(ok,where):
    if not ok:raise ArithmeticError(where)


def certify():
    pi_hi=Q(22,7)
    q=Q(".303")
    mu=Q(".287")
    hi=Q("1.00001")
    vlo=Q(".98")
    dv=Q(".00004")
    dalpha=Q("1e-9")
    half=Q(1,2)
    U=Q(".4")
    R=Q(8)
    need(U**2+(mu*hi)**2<half**2,'transverse gap')
    M,L=Q('2.435e18'),Q('50e-6')/Q('1.973269804e-16')
    omega4=q*q*6*(M/L)**2*Q('2e-25')
    need(Q('.28')**4*omega4<Q('.000511')**4<mu**4*omega4,'mass')
    need(1024*vlo/hi>1000 and 1024*Q('1.01')/Q('.99999')<1068,'impulse')
    need(766*vlo/hi>750,'shorter impulse')
    g=pi_hi*half**2/(2*vlo)
    lz=sum((-g)**i/factorial(i) for i in range(4))
    need(1>g>0 and lz>Q('.66'),'LZ amplitude')
    core=2*(dv/vlo**2*(R**3/3+half*R**2/2)+mu*dalpha/vlo*R**2/2)
    # Bound the 1/|b| integral by width/8.
    tail=half/(2*R)+mu*dalpha*(1068-R)/(2*R)
    join=mu*dalpha*R/(2*R)
    need(core<Q('.016') and 4*tail<Q('.126') and 2*join<Q('1e-8'),'propagator')
    need(lz-core-4*tail-2*join>half,'transition amplitude')
    C=q*q/(2*pi_hi**2)
    need(C>Q('.00464'),'two spins')
    for D,claim in [(Q(1000),Q('30.9')),(Q(750),Q('17.38'))]:
        longitudinal=D**2/3-2*R**2+4*R**3/(3*D)
        energy=C*U**2/2*half**2*longitudinal
        need(energy>claim>2*Q('8.3')+Q('.02'),'endpoints')
        print('Minimum impulse',D,'energy sum greater than',claim)
    need(Q('30.9')>Q('1.86')*2*Q('8.3'),'budget ratio')
    # Optional finite matching adjustment. asinh(1100/mu_true)<10.
    need(sum(Q(10)**i/factorial(i) for i in range(12))>2*1100/Q('.28')+1,'log')
    need(q**2/(2*3**2)*10/3*Q('1.01')**2<Q('.02'),'two endpoint adjustments')


def spinor_tests():
    # Check the minimum by diagonalizing the exact sum operator after
    # direct integration across finite kinetic-momentum crossings.
    for l in [0,.2,.4]:
        for sign in [-1,1]:
            def H(b):
                m=sign*.28611891*(1+5e-10*b)
                return np.array([[b,l-1j*m],[l+1j*m,-b]])
            def rhs(b,z):
                return (-1j*H(b)@z.reshape(2,2)/(.995+2e-5*b)).ravel()
            sol=solve_ivp(rhs,[-13,19],np.eye(2,dtype=complex).ravel(),
                          method='DOP853',rtol=2e-12,atol=2e-14)
            need(sol.success,'spinor integration')
            U=sol.y[:,-1].reshape(2,2)
            (wi,_),Vi=np.linalg.eigh(H(-13))
            (_,wf),Vf=np.linalg.eigh(H(19))
            wi=-wi
            P=abs(Vf[:,1].conj()@U@Vi[:,0])**2
            minimum=wi+wf+np.linalg.eigvalsh(H(-13)+U.conj().T@H(19)@U)[0]
            formula=wi+wf-np.sqrt((wi+wf)**2-4*wi*wf*P)
            need(.25<P<1 and abs(minimum-formula)<1e-8,'eigenvalue check')
            need(minimum>=2*wi*wf*P/(wi+wf),'harmonic mean')
    print('Six independent spinor and endpoint comparisons passed.')


if __name__=='__main__':
    certify()
    spinor_tests()

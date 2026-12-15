"""Lepton Pauli audit of the empty-shell one-way histories, with a count clock."""
import argparse
import csv
from fractions import Fraction as F
import math
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

HERE = Path(__file__).resolve().parent
ETA = (1e-10,1e-8,1e-6,1e-4)
MU = .01
K = math.sqrt(1-4*MU**2)
G = 5.1e-7
Q = 20
N = 160
GL = 12
FIELDS = ('eta n field gas visible J Y V parent leptons radius floor all_ratio '
          'half_ratio min_removed capacity').split()


def read(path):
    with path.open() as fin:
        return list(csv.DictReader(fin))


def initial(src):
    rows = read(src/'HDBLAST_SEQUENCE_20261215'/'late.csv')
    r, = [r for r in rows if (r['case'],r['drag'],r['stretch'],r['q0'],r['start'],r['model'])
          == ('0-16384','0.3','1','0.333333333333','20','sweep')]
    beta = F(r['beta'])
    W = F(r['hidden_start'])*Q**2
    assert F(1477,1000) < beta < F(1478,1000) and 399 < Q**2-W < 400
    return float(beta),float(W)


def clock():
    # Upper rectangles for integral J/J_i da on a=t^2. The lower derivative
    # b_i uses rational kappa below true kappa, beta above its input bound.
    k = F(99979,100000)
    assert k*k < 1-4*F(1,100)**2
    beta = F(1478,1000)
    def lower(t):
        x = beta*Q/(k*k*t**3)
        poly = 1
        for j in range(8,0,-1):
            poly = 1+x*poly/j
        return k*t*(1-1/poly)/(Q*x)
    divisions = 500
    scale = 10**17
    u = scale
    area = F(0)
    for i in range(divisions,10*divisions):
        h = F(2*i+1,divisions**2)
        area += u*h
        x = h*lower(F(i,divisions))
        u = math.ceil(u/(1+x+x*x/2))
    area = (area+u/lower(F(10)))/scale
    assert area < F(123,10)
    # The closed form uses 6 pi^2 C (2 J_i) / g_L = 20 beta J_i.
    ratio = F(341,10)
    assert ratio**3 < F(3,2)**3 * 20*F(1477,1000)*399
    knot = F(133,10)
    for a in (knot, F(1000)):
        y = (a+49*knot)/50
        assert ratio**3*(1-y/(2*a))**4 > y**3
    print('Rational upper sum with tail', float(area), '99 percent requires n >', math.log(1000))


def panel(h,order):
    # Integrate cardinal polynomials through each interior node and the endpoint.
    x,w = leggauss(order)
    P = legvander(x,order)
    d = P[:,1:].copy()
    d[:,0] += 1
    d[:,1:] -= P[:,:-2]
    return h*(1+x)/2, h*w/2, (h/4)*(d@P[:,:-1].T)*w


def solve(eta,beta,W,steps,order):
    # Volterra collocation in the convention of the prior portal/check.py.
    # Also integrate the particle loss directly to avoid subtraction at early times.
    phase = 6*math.pi**2*(N*beta/(8*math.pi**2))/GL
    J0 = J = Q**2-W
    V = L = 0.
    x,weights,H = panel(1/steps,order)
    k = packets = np.empty(0)
    Y = J
    rows = []
    for i in range(12*steps+1):
        n = i/steps
        if i%(steps//8)==0:
            a = math.exp(n)
            D = packets@np.hypot(k,a*MU)
            U = packets.sum()
            assert abs(2*J+U+L-2*J0) < 2e-9
            radius = (phase*L)**(1/3)
            floor = .75*L*radius
            cap = (4*V/3)**.75 / phase**.25
            ratio = floor/V if V>0 else 0.
            removed = max(0.,1-cap/L) if L>0 else 0.
            rows.append([eta,n,a*J/Y,D/Y,V/Y,J,Y,V,U,L,radius,floor,ratio,2*ratio,removed,cap])
        if i==12*steps:
            break
        a = np.exp(n+x)
        af = math.exp((i+1)/steps)
        active = J>0
        if active:
            k = np.r_[k,.5*K*a]
        E = np.hypot(MU,k/a[:,None])
        q = np.sqrt(Y+W)/a**2
        logj = np.zeros(order)
        for _ in range(36):
            rate = (eta*MU**2/G)/(q[:,None]*E)
            age = H @ rate
            if active:
                Ji = J*np.exp(logj)
                tau = beta*Ji/(K*K*a**3*q)
                alpha = K*(-np.expm1(-tau)/tau)/q
                lognext = -H@alpha
                new = 2*Ji*alpha*np.exp(age[:,-order:].diagonal())
                stock = np.column_stack((np.broadcast_to(packets,(order,len(packets))), H*new))
            else:
                Ji = lognext = np.zeros(order)
                stock = packets[None,:]
            live = stock*np.exp(-age)
            emitted = (rate*live).sum(axis=1)
            heat = a*(rate*live*E).sum(axis=1)
            Yn = a*(Ji+(E*live).sum(axis=1))+V+H@heat
            qnext = np.sqrt(Yn+W)/a**2
            error = max(abs(qnext/q-1).max(),abs(lognext-logj).max())
            q,logj = qnext,lognext
            if error < 1e-13:
                break
        else:
            raise ArithmeticError('collocation did not converge')
        if active:
            J *= math.exp(-weights@alpha)
            if J < 1e-50:
                J = 0.
            packets = np.r_[packets,weights*new]
        packets *= np.exp(-weights@rate)
        V += weights@heat
        L += weights@emitted
        Ynext = af*J + packets@np.hypot(af*MU,k)+V
        trace = a*(Ji+MU**2*(live/E).sum(axis=1))
        assert abs(Ynext-Y-weights@trace) < 2e-11*Ynext
        Y = Ynext
    return np.array(rows)


def main(src,write):
    clock()
    beta,W = initial(src)
    J0 = Q**2-W
    floor = 1.5*J0*(20*beta*J0)**(1/3)
    print('Full conversion count and floor',2*J0,floor)
    replay = read(src/'HDBLAST_PORTAL_20261215'/'history.csv')
    tables = []
    for eta in ETA:
        coarse = solve(eta,beta,W,8,8)
        t = solve(eta,beta,W,16,10)
        np.testing.assert_allclose(t,coarse,rtol=1e-9,atol=1e-11)
        rows = [[float(r[c]) for c in ['n','field','gas','visible']]
                for r in replay if r['channel']=='vacuum' and float(r['eta'])==eta]
        np.testing.assert_allclose(t[:,1:5],rows,rtol=0,atol=1.6e-5)
        assert abs(t[-1,9]/(2*J0)-1)<1e-10
        assert t[-1,11] > 13660 and abs(t[-1,11]/floor-1)<1e-10
        assert np.max(t[:,12]) < 1 if eta==ETA[0] else t[-1,12]>1
        print('eta, max and end all_ratio, final minimum removed',eta,t[:,12].max(),t[-1,12],t[-1,14])
        tables.append(t)
    result = np.vstack(tables)
    path = HERE/'bound.csv'
    if write:
        with path.open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(FIELDS)
            w.writerows([[format(v,'.13g') for v in row] for row in result])
    records = read(path)
    assert len(records)==388 and list(records[0])==FIELDS
    np.testing.assert_allclose([[float(r[c]) for c in FIELDS] for r in records],result,rtol=2e-9,atol=1e-12)
    print('Verified',len(records),'bound.csv')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--source',type=Path,default=HERE.parent)
    args = parser.parse_args()
    main(args.source,args.write)

"""Upper bounds for a finite-time, first-order, independent-parent experiment."""
import argparse
import csv
from math import comb, exp as scalar_exp, isclose
from pathlib import Path

from mpmath import iv
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
iv.dps = 45
I, exp, sqrt = iv.mpf, iv.exp, iv.sqrt
mu, qi, g = I('.01'), I(20), I('5.1e-7')
kap = sqrt(1-4*mu**2)
p = kap/2
edge = mu**2/(1+kap)
split = I('1.05')*edge
FIELDS = ('eta horizon first_k_floor first_k_ceiling first_cap broad_cap '
          'edge_cap all_above_edge span_max').split()
HORIZONS = [('1e-10','.31486'),('1e-8','.0258997'),
            ('1e-6','.00253203'),('1e-4','.000252628')]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def compare(eta,T,beta,W):
    j = qi**2-W-kap**3*(exp(3*T)-1)/(3*beta)
    assert j>0
    Q = sqrt(j+W*exp(-T))
    C1 = eta*mu**2/(g*Q)
    U = exp(T/2)
    lower = edge*exp(edge*sqrt(exp(-3*T/2)/(40*C1*kap**2)))
    upper = edge*exp(2*T)
    assert edge < lower < upper < mu < p
    def weight(k):
        return 1/k+2*k/(3*mu**2)
    assert weight(split)>weight(p*exp(T)) and weight(split)>1/mu**2
    assert weight(lower)>weight(upper)
    # Minkowski estimate. Integral of e^z [integral_z^T e^(3v/2) dv]^2.
    J = I(4)/9*(exp(3*T)*(exp(T)-1)-I(4)/5*exp(3*T/2)*
                (exp(5*T/2)-1)+(exp(4*T)-1)/4)
    pref = 80*C1*kap**2/(iv.pi*g*Q)
    first = pref*J*weight(lower)
    broad = pref*J*weight(split)

    # Hilbert-Schmidt estimate for the narrow strip, w = U - exp(z/2).
    span = 2*split*(U-1)/(g*Q)
    assert span < 2 and sqrt(1+(mu*exp(T)/p)**2) < 2
    def moment(d):
        total = I(0)
        for i in range(1,6):
            n = i+d+2
            total += ((-1)**(i-1)*comb(5,i)*U**(5-i)*(U-1)**n
                      *(U/n-(U-1)/(n+1)))
        return I(8)/5*total
    alpha = 2*edge/(g*qi)
    a0 = 1+split/p
    a1 = 2*(split/mu)**2
    K = ((a0+a1)*moment(0)-a0*alpha**2*moment(2)/36
         +a0*alpha**4*moment(4)/675)
    narrow = pref*K/edge
    assert 0<first<1 and 0<broad<narrow<1

    # Independent direct integration in birth time for both kernels.
    t,u,h,w0,w1 = [float(b.mid) for b in (T,U,alpha,a0,a1)]
    def shape(z):
        length = u-scalar_exp(z/2)
        arg = h*length
        return 2*length*(w0*(1-arg**2/36+arg**4/675)+w1)
    def direct(z,kind):
        if kind==0:
            value = ((scalar_exp(1.5*t)-scalar_exp(1.5*z))/1.5)**2
        else:
            value = shape(z)*(scalar_exp(2.5*t)-scalar_exp(2.5*z))/2.5
        return scalar_exp(z)*value
    for kind,val in enumerate((J,K)):
        num = quad(direct,0,t,args=(kind,),epsabs=1e-22,epsrel=1e-10)[0]
        assert isclose(float(val.mid),num,rel_tol=1e-10)
    result = (eta,T,lower,upper,first,broad,narrow,max(broad,narrow),span)
    assert all(x.delta < I('1e-27') for x in result)
    return [float(x.mid) for x in result]


def main(write):
    seed, = [r for r in read(HERE.parent/'HDBLAST_SEQUENCE_20261215'/'late.csv')
             if (r['case'],r['stretch'],r['drag'],r['start'],r['model'],r['q0'])==
             ('0-16384','1','0.3','20','sweep','0.333333333333')]
    beta,W = I(seed['beta']),qi**2*I(seed['hidden_start'])
    free = read(HERE/'source.csv')
    table = []
    for eta,T in HORIZONS:
        row, = [r for r in free if float(r['eta'])==float(eta) and float(r['n'])==.125]
        assert I(row['first_H_upper']) < I(T)
        table.append(compare(I(eta),I(T),beta,W))
    path = HERE/'duration.csv'
    if write:
        with path.open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(FIELDS)
            w.writerows([[format(x,'.13g') for x in row] for row in table])
    original = read(path)
    assert len(original)==4 and list(original[0])==FIELDS
    for row,data in zip(original,table,strict=True):
        for key,x in zip(FIELDS,data,strict=True):
            assert isclose(float(row[key]),x,rel_tol=1e-11)
    print('Checked four finite-duration comparisons, upper bounds',[r[-2] for r in table])


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)

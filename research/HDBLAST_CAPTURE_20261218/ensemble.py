"""Scaled laws for a distribution of q in the weak-splitting limit."""
from pathlib import Path
import csv
import sys
from math import sqrt, pi, exp, isclose
from scipy.integrate import quad
sys.path.insert(0, str(Path(__file__).resolve().parent))
from width import A,B,W0,a,c,d,gamma,alpha
from crossover import D
from shared import poles

# u = B (q-d) / h^2.  q uniform in [d(1-r), d(1+r)] means u uniform
# in [-R,R], R = B d r/h^2. Hold R, not r, fixed as h tends to zero.
k = D*sqrt(alpha)/A
l = c*sqrt(alpha/a)*d*alpha/a/A
assert isclose(k+l,gamma,rel_tol=1.e-13)


def average(R,T):
    assert R>0 and T>=0
    lo=sqrt(max(1-R,0))
    hi=sqrt(1+R)
    plateau=max(R-1,0)/(2*R)
    if T==0:
        return 1/A**2
    # y = 2 k T sqrt(1-u). Trim after 70 by exponential dominance.
    lower=2*k*T*lo
    upper=min(70.,2*k*T*hi)
    val=0.
    if lower<upper:
        val,err=quad(lambda y:y*exp(-y*(1+(l/k)*(y/(2*k*T))**2)),lower,upper,
                     epsabs=5.e-14,epsrel=2.e-13)
        assert err<1.e-10
    result=(plateau+val/(4*R*k*k*T*T))/A**2
    if T<1:
        raw=quad(lambda x:x*exp(-2*T*x*(k+l*x*x)),lo,hi,
                 epsabs=1.e-13,epsrel=1.e-12)[0]
        assert abs(result-(plateau+raw/R)/A**2)<1e-11
    return result


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("k, l",k,l)
    h=.00125
    even=poles(0.,W0)[-1]
    rows=[]
    for r in (1.e-4,1.e-3,1.e-2):
        R=B*d*r/h**2
        frac=max(R-1,0)/(2*R)
        odd=frac/A**2
        vals=[average(R,t) for t in [.001,.01,.1,1.]]
        assert all(1>=x>y for x,y in zip([1/A**2,*vals],vals+[odd]))
        if R>1:
            T=20
            assert abs((average(R,T)-odd)*4*R*k*k*T*T*A**2-1)<2.e-5
        out=[r,R,frac,odd,(odd+even)/2,*vals]
        rows.append(out)
        print(*out)
    path=Path(__file__).with_suffix('.csv')
    if sys.argv[1:]==['--write']:
        with path.open('w') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow('r_ref R above odd_late incoherent_late T_001 T_01 T_1 T_one'.split())
            w.writerows(rows)
    else:
        assert not sys.argv[1:]
        with path.open() as f:
            saved=list(csv.reader(f))[1:]
        assert len(saved)==len(rows)
        for row,ref in zip(rows,saved):
            assert len(row)==len(ref)
            assert all(isclose(x,float(y),rel_tol=1.e-8,abs_tol=1.e-13)
                       for x,y in zip(row,ref))


if __name__=='__main__':
    main()

"""How a spread in coupling changes the outgoing bound fraction."""
import csv
import os
from pathlib import Path
import sys
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from scipy.optimize import brentq
from spread import Poles, gauss, A as a, D as d, H as h, WIDTHS
from times import walks


def recoil(n):
    """Precompute the two free contact transforms above the band."""
    E,w=gauss(n,2.24,2.26)
    w=w/.02
    u,v=gauss(n,0.,1.)
    t=u/(1-u)
    v=(2/np.pi)*v/(1-u)**2
    z=E[:,None]-1+t*t
    y=a/(z-a)
    assert y.max()<.633
    path=walks()
    p=np.array([path[2*k]/6**(2*k) for k in range(51)])
    f=np.polynomial.polynomial.polyval(y*y,p[:-1])/(z-a)
    g=y*np.polynomial.polynomial.polyval(y*y,p[1:])/(z-a)
    plus,minus=a*(f-g),a*(f+g)

    def factor(q,split,energy):
        # L = (2/pi) integral of the positive resolvent on t>=0
        L=(1/(z-d-q*minus-split**2/(z-d-q*plus)))@v
        k=np.sqrt(E)
        rate=2/k/(1+L/k)**2
        return w@(L*rate), w@(rate/np.sqrt(E-1-energy))
    return factor


class Study:
    def __init__(self,n):
        self.n=n
        self.p=Poles(6*n)
        self.factor=recoil(n)

    def matched(self,x):
        w,dw=self.p.W(x)
        u=1-x*x*w
        delta=(a+d*w)*x*x/u
        z=2*a/(2*a+(d+delta)*(2*w+x*dw))
        return delta,2*a*x/(u*z),z,1.

    def sample(self,r,split):
        edge=d*r
        nodes,weights=gauss(self.n,-edge,edge)
        total=sum(wt*self.factor(d+delta,split,0)[0] for delta,wt in zip(nodes,weights))/(2*edge)
        vals=np.zeros(4)
        offset=self.p.offset if split else 0.
        for j in ([0,1] if split else [1]):
            def level(x):
                if split:
                    delta,jac,z,_,odd,_=self.p.level(x,j)
                    return delta,jac,z,odd
                return self.matched(x)
            def solve(delta):
                return brentq(lambda x:level(x)[0]-delta,0.,.55,xtol=1e-16)
            if j and offset>=edge:
                continue
            left=solve(-edge) if j==0 else 0.
            right=solve(edge)
            marks=[left]
            if j and split:
                x=self.p.scale
                while x<right:
                    marks.append(x)
                    x*=2
            marks.append(right)
            mass=0.
            for low,high in zip(marks,marks[1:]):
                points,weights=gauss(self.n,low,high)
                for x,wt in zip(points,weights):
                    delta,jac,z,odd=level(x)
                    e=-a*x*x
                    weight=wt*jac/(2*edge)
                    mass+=weight
                    _,f=self.factor(d+delta,split,e)
                    b=weight*f*z*odd
                    vals+=b*np.array([1.,1+e,z,float(j)])
            assert abs(mass-(1 if j==0 else (edge-offset)/(2*edge)))<2.e-10
        assert 0<vals[2]<vals[0]<total<.5
        return [r,split,total,vals[0],total-vals[0],vals[1],vals[2],vals[3]]

    def compute(self):
        return np.array([self.sample(r,t) for r in WIDTHS for t in [0.,h]])


def direct_check():
    """Direct coupling integration with angular rather than Laplace residues."""
    from spread import Direct
    op=Direct(20)
    factor=recoil(20)
    def eigen(delta,h0,j):
        q=d+delta
        def solve(x,detail=False):
            w,dw=op.W(x)
            diff=q*((1+x*x)*w-1)
            radius=np.hypot(diff,h0)
            shifted=-delta+x*x*(a+q*w)
            corr=h0*h0/(radius+diff)
            if not detail:
                return shifted+corr if j else shifted-2*diff-corr
            small=corr/(2*radius)
            even,odd=(small,1-small) if j else (1-small,small)
            slope=2*a*x+q*(odd*x*(2*w+x*dw)-even*(2*x*w+(2+x*x)*dw))
            return 2*a*x/slope,odd
        x=brentq(solve,0.,.55,xtol=1e-16)
        z,odd=solve(x,True)
        b=factor(q,h0,-a*x*x)[1]*z*odd
        return np.array([b,b*(1-a*x*x),b*z,b*j])
    rows=[]
    for r in WIDTHS:
        edge=d*r
        for split in [0.,h]:
            result=np.zeros(4)
            if split:
                u,w=gauss(18,-edge,edge)
                for delta,wt in zip(u,w):
                    result+=wt*eigen(delta,split,0)
                u,w=gauss(96,0.,np.log1p((edge-op.offset)/1.e-9))
                y=op.offset+1.e-9*np.expm1(u)
                jac=1.e-9*np.exp(u)
            else:
                u,w=gauss(32,0.,1.)
                y=edge*u*u
                jac=2*edge*u
            for delta,wt in zip(y,w*jac):
                result+=wt*eigen(delta,split,1)
            rows.append(result/(2*edge))
    return np.array(rows)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    table=Path(__file__).with_suffix('.csv')
    head='r h excited bound free bound_energy donor_time_mean shallow_bound'.split()
    rows=Study(24).compute()
    for n in [12,18,32]:
        check=Study(n).compute()
        discrepancy=np.max(abs(rows-check))
        print(n,discrepancy)
        assert discrepancy<(1.e-7 if n==12 else 1.e-9)
    for row in rows:
        print(*row)
    independent=direct_check()
    print('Direct coupling vs inverse, maximum difference',np.max(abs(independent-rows[:,[3,5,6,7]])))
    np.testing.assert_allclose(independent,rows[:,[3,5,6,7]],atol=2.e-10,rtol=0.)
    # Shallow fraction of outgoing bound probability, distinct from the bare-donor control.
    assert .978 < rows[1,7]/rows[1,3] < .979
    assert abs(rows[-2,3]-rows[-1,3])<.002
    if sys.argv[1:]==['--write']:
        with table.open('w') as f:
            out=csv.writer(f,lineterminator='\n')
            out.writerow(head)
            out.writerows(rows)
    else:
        assert not sys.argv[1:]
        with table.open() as f:
            reader=csv.reader(f)
            assert next(reader)==head
            saved=np.array(list(reader),float)
        np.testing.assert_allclose(rows,saved,atol=1.e-10,rtol=0)


if __name__=='__main__':
    main()

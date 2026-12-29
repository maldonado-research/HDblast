"""Pulse bounds from stored samples. Optional independent Gaussian evolution at g=0."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt
import os
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
SCALE=10**15
if not __debug__:
    raise SystemExit('Enable assertions')


def read(name):
    with (ROOT/name).open(newline='') as f:
        return list(csv.DictReader(f))


def ceil_q(x):
    return Q(-((-SCALE*x)//1),SCALE)


def sqrt_up(x):
    assert x>=0
    return Q(isqrt(SCALE**2*x.numerator//x.denominator)+1,SCALE)


def cos_below(x):
    # Alternating Taylor series through x^10.
    assert 0<=x<=Q(157,100)
    return max(Q(0),sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(6)))


def squeeze_cap(x):
    # (cosh x - 1)/2, with the tail after degree 22 bounded geometrically.
    assert 0<=x<=2
    return ceil_q(sum(x**(2*k)/factorial(2*k) for k in range(1,12))/2+
                  x**24/factorial(24))


def replay_floor(lines,m2,p2):
    # Propagate enclosures of two homogeneous solutions through the
    # entire time interval, including free precession before and after.
    assert min(m2,p2)>0
    a=(Q(1),Q(0),Q(0),Q(0))
    c=(Q(0),Q(1),Q(0),Q(0))
    for (t,r,f),(tn,rn,fn) in zip(lines,lines[1:]):
        h=tn-t
        d,e=rn-r,fn-f
        W=1+rn**2*max(f,fn)
        assert h*h*W<1
        # Power coefficients of 1 + kappa on the rescaled cell [0,1].
        z=(1+r*r*f,2*r*d*f+r*r*e,d*d*f+2*r*d*e,d*d*e)
        C,D,B=(sum(v/(i+j+1) for i,v in enumerate(z)) for j in range(3))
        yy,yp=1-h*h*(C-D),h-h**3*(D-B)
        py,pp=-h*C,1-h*h*D

        def advance(y,p,ey,ep):
            sup=(abs(y)+ey+h*(abs(p)+ep))/(1-h*h*W/2)
            ey1=abs(yy)*ey+abs(yp)*ep+h**4*W**2*sup/24
            ep1=abs(py)*ey+abs(pp)*ep+h**3*W**2*sup/6
            return (ceil_q(yy*y+yp*p),ceil_q(py*y+pp*p),
                    ceil_q(ey1)+Q(1,SCALE),ceil_q(ep1)+Q(1,SCALE))
        a,c=advance(*a),advance(*c)
    return m2*max(0,abs(a[0])-a[2])**2+p2*max(0,abs(c[0])-c[2])**2


def area(p,h,r,s,f,j):
    # Exact integral of R^p F for linear R and F on a time cell.
    # The product has degree p+1. Integrate in the Bernstein basis.
    return h*sum(r**(p-i)*s**i*((p+1-i)*f+(i+1)*j)
                 for i in range(p+1))/((p+1)*(p+2))


def enclose(lines,b,Y20,Y40):
    t,R,F=zip(*lines)
    assert F[0]==F[-1]==0 and min(F)>=0 and min(R)>0
    assert all(x<y for x,y in zip(t,t[1:])) and all(x<=y for x,y in zip(R,R[1:]))
    assert Y40>=Y20**2 and Y20>0
    I=[k for k,f in enumerate(F) if f>0]
    assert I
    first,last=I[0]-1,I[-1]+1
    D=t[last]-t[first]
    K=J=v=y=angle=Q(0)
    for i in range(first,last):
        h=t[i+1]-t[i]
        u=(h,R[i],R[i+1],F[i],F[i+1])
        weight=area(2,*u)
        J+=abs(b)*area(3,*u)
        K+=weight
        d2=(b*R[i+1])**2
        assert h*weight<1
        y=ceil_q((y+weight*(v+sqrt_up(Y20+d2)))/(1-h*weight))
        v=ceil_q(v+h*y)
        angle=ceil_q(angle+weight*sqrt_up((Y40-Y20**2)/4+d2*Y20))
    survival=cos_below(angle)**2 if angle<=Q(157,100) else Q(0)
    # Short-pulse conditions. The displacement and squeeze bounds
    # apply to a free pump replay of this same history.
    assert D<=1 and D*K<cos_below(D)
    disp=(J*(1-D*K/4)*cos_below(D/2))**2/2
    sq=(K*(cos_below(D)-D*K/4))**2/4
    return dict(D=D,K=K,J=J,H_ceiling=y*y/2,angle_ceiling=angle,
                overlap_floor=survival,disp_floor=disp,sq_floor=sq,
                free_ceiling=J*J/2+K*K/4,short_ceiling=K*K/4,
                all_ceiling=squeeze_cap(K))


@lru_cache(None)
def feynman(g,N,L):
    os.environ['OPENBLAS_NUM_THREADS']='1'
    if str(ROOT) not in sys.path:
        sys.path.insert(0,str(ROOT))
    from state import System
    h=.001
    plus,minus=(System(g+x,N,L,(32,)).ground().G for x in (h,-h))
    return g*(plus-minus)/(2*h)


def free(lines,b,step):
    os.environ['OPENBLAS_NUM_THREADS']='1'
    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.interpolate import CubicSpline
    t,r,f=np.asarray(lines,dtype=float).T
    curve=CubicSpline(t,np.column_stack((r,f)))
    b=float(b)

    def rhs(at,w):
        m,p,c,u,s,v=w
        R,F=curve(at)
        k=R**2*max(F,0.)
        return (p,k*R*b-(1+k)*m,u,-(1+k)*c,v,-(1+k)*s)

    sol=solve_ivp(rhs,(t[0],t[-1]),(0.,0.,1.,0.,0.,1.),method='DOP853',
                  rtol=2.e-12,atol=1.e-14,max_step=step*max(np.diff(t)))
    assert sol.success
    m,p,c,u,s,v=sol.y[:,-1]
    L=np.array([[c,s],[u,v]])
    z=np.array([m,p])
    assert abs(np.linalg.det(L)-1)<1.e-10
    V=(L@L.T+np.eye(2))/2
    prob=np.exp(-.5*z@np.linalg.solve(V,z))/np.sqrt(np.linalg.det(V))
    return np.array([z@z/2,((c-v)**2+(s+u)**2)/4,prob])


def rounded(v,key):
    # Envelope bounds in the table round out to twelve decimal places.
    scale=10**12
    if key.endswith('_ceiling'):
        n=-((-v*scale)//1)
    elif key.endswith('_floor'):
        n=v*scale//1
    else:
        return f'{float(v):.13g}'
    return f'{n//scale}.{n%scale:012}'


def create(extended):
    pulses={}
    for p in read('pulses.csv'):
        pulses.setdefault(p['run'],[]).append(tuple(Q(p[k]) for k in ('eta','R','F')))
    table=[]
    for r in read('results.csv'):
        name=r['run']
        data=pulses.pop(name)
        g,b,H,overlap,chi0,G,Y20,Y40=(Q(r[k]) for k in
                                  ('g','b','H','overlap','chi0','G','Y20','Y40'))
        # Quantum ground virial from the initial moments of the simulation.
        virial=2*(G-chi0)+1-2*Y20
        box=enclose(data,b,Y20,Y40)
        K0,K,Y2,m,p=(Q(r[k]) for k in ('K0','K','Y2','mean','Pmean'))
        center=(m*m+p*p)/2
        cap=box['all_ceiling']
        gain=K-K0-center
        actual=Y2-m*m
        T=data[-1][0]-data[0][0]
        assert T<=1 and T*box['K']<cos_below(T) and 1+2*K0>=2*Y20
        box.update(center=center,residual=H-center,var_gain=gain,
                   var_ceiling=(1+2*K0)*cap+abs(2*Y20-1-2*K0)*sqrt_up(cap*(1+cap)),
                   T=T,early_ceiling=2*Y20*box['short_ceiling'],
                   varY=actual,mix_floor=replay_floor(data,Y20,1+2*K0-Y20))
        if b==0:
            assert center<Q(1,10**14)
        assert 0<=H<=box['H_ceiling'] and overlap>=box['overlap_floor']
        row=dict(run=name,g=r['g'],b=r['b'],M=r['M'],H=r['H'],overlap=r['overlap'],
                 virial=f'{float(virial):.12g}')
        row.update({k:rounded(v,k) for k,v in box.items()})
        if g==0:
            assert box['disp_floor']+box['sq_floor']<=H<=box['free_ceiling']
            assert box['sq_floor']<=H-center<=box['short_ceiling']
            assert 0<=actual-box['mix_floor']<Q(1,100000)
            assert gain<=box['early_ceiling']
            if extended:
                a=free(data,b,.5)
                t=free(data,b,.25)
                assert max(abs(a-t))<1.e-8
                assert abs(t[0]+t[1]-float(H))<1.e-6
                assert abs(t[2]-float(overlap))<1.e-7
                row.update(cubic_disp=f'{t[0]:.12g}',cubic_sq=f'{t[1]:.12g}',
                           cubic_overlap=f'{t[2]:.12g}')
        elif extended and r['tag']=='base' and r['M']=='1':
            check=feynman(float(g),int(r['N']),float(r['L']))
            assert abs(check-float(virial))<2.e-5
            row['FH']=f'{check:.12g}'
        if g>0:
            assert box['mix_floor']-actual>Q(9,10000)
            if b==1 and g>=3:
                assert gain>box['early_ceiling']
                assert H-center>cap
        table.append(row)
    assert not pulses and table
    return table


if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--write',action='store_true')
    args.add_argument('--extended',action='store_true')
    opts=args.parse_args()
    extended=opts.extended or opts.write
    rows=create(extended)
    if opts.write:
        fields=list(dict.fromkeys(k for r in rows for k in r))
        with (ROOT/'limits.csv').open('w',newline='') as f:
            out=csv.DictWriter(f,fields,lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    for r,s in zip(rows,read('limits.csv'),strict=True):
        for k,v in r.items():
            if k.startswith('cubic_') or k=='FH':
                assert abs(float(s[k])-float(v))<1.e-8
            else:
                assert s[k]==v
    print('Pulse inequalities verified',len(rows))
    if extended:
        print('Free pump evolution verified',sum('cubic_sq' in r for r in rows))

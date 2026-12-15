"""Upper bounds on the uncomputed high-momentum tails of the free Dirac probes."""
import argparse
import csv
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from dirac import Free, histories, check, K_MAX, TURNS


def product(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(min(len(a),len(b)))]


def angles(x):
    # x[0]=0. Taylor majorants for atan and (1+u^2)^(-1/2)
    # composed with an argument whose increments have majorant x.
    one = [1]+[0]*(len(x)-1)
    angle, inverse, power = [0]*len(x), one, one
    for i in range(1,len(x)):
        power = product(power,x)
        angle = [a+b/i for a,b in zip(angle,power)]
        inverse = [a+b for a,b in zip(inverse,power)]
    return angle,inverse


def rotation(k,q):
    angle,inv = angles([0]+[a/k for a in q])
    inv = [a/k for a in inv]
    for i in range(3):
        slope = [j*a/2 for j,a in enumerate(angle) if j]
        argument = product(slope,inv)
        if i==2:
            return argument
        angle,factor = angles([0]+argument[1:])
        inv = product(inv,factor)


def bounds(bg,steps,per_octave):
    # Independent scale and Hubble ceilings for each time subinterval.
    times = np.linspace(bg.edges[:-1],bg.edges[1:],steps+1,axis=1)
    S,U,a = bg(times.ravel()).reshape(3,TURNS,steps+1,1)
    Y = np.sqrt(S**2+U**2+bg.w/a**4)[:,:-1]
    W = a[:,1:]/bg.K
    length = np.diff(times,axis=1)[:,:,None]*bg.K/a[:,:-1]
    f = 1+2*Y**2
    f1 = 3*Y**2+6*Y**3
    f2 = 6*(Y**2+1.5*Y**3)+18*Y**4+12*Y*(Y+3*Y**2)
    A = W**2*f
    A1 = W**3*(2*Y*f+f1)
    A2 = W**4*(6*Y**2*f+5*Y*f1+f2)
    q0 = bg.mu*W*Y
    q1 = bg.mu*W**2*Y*np.sqrt(1+Y**2)
    q2 = A*q0
    q3 = A*q1+A1*q0
    q4 = A*q2+2*A1*q1+A2*q0

    k = K_MAX*2.**(np.arange(5*per_octave+1)/per_octave)
    edge,rate = rotation(k,[q1,q2/2,q3/6,q4/24])
    arc = (rate*length).sum(axis=1)
    local = (edge[:,0]+edge[:,-1]+arc)/2
    global_bound = (edge[0,0]+edge[:,-1]+arc.cumsum(axis=0))/2
    previous = np.vstack([np.zeros_like(k),global_bound[:-1]])
    growth = 2*previous*local+local**2

    result = []
    for ell in [2,4]:
        ref = .5*(2/math.pi)**((ell+1)/2)*math.gamma((ell+1)/2)
        ratio = k/np.r_[k[1:],np.inf]
        weight = k**(ell+1)*(1-ratio**(7-ell))/(7-ell)
        result.append((growth*weight).sum(axis=1)/(ref*bg.width**(ell+1)))
    return np.array(result).T


def main(write=False):
    with (HERE/'dirac.csv').open(newline='') as f:
        data = list(csv.DictReader(f))
    check(len(data)==2*TURNS and K_MAX==8,'probe length')
    rows = []
    for i,r in enumerate(histories()):
        bg = Free(r)
        tail = bounds(bg,16,32)
        coarse = bounds(bg,8,16)
        check(np.all((tail>0)&(tail<=coarse*(1+1e-12))),'refinement')
        for j,(t2,t4) in enumerate(tail):
            q = data[i*TURNS+j]
            check(q['stretch']==r['stretch'] and int(q['turn'])==j+1,'join')
            gamma2 = (float(q['I2'])+t2)*(2**1.5 if j==0 else 1)
            gamma4 = (float(q['I4'])+t4)*(2**2.5 if j==0 else 1)
            rows.append({key:q[key] for key in ('case','stretch','drag','q0','turn')} |
                        dict(tail2=t2,tail4=t4,gamma2=gamma2,gamma4=gamma4))
    for key in ('tail2','tail4','gamma2','gamma4'):
        print(key,max(r[key] for r in rows))
    check(max(r['gamma2'] for r in rows)<1.001 and max(r['gamma4'] for r in rows)<1.926,
          'probe moment comparison')
    path = HERE/'uv.csv'
    if write:
        with path.open('w',newline='') as f:
            out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            out.writeheader()
            for q in rows:
                out.writerow({k:v if isinstance(v,str) else format(v,'.13g')
                              for k,v in q.items()})
    with path.open(newline='') as f:
        for old,new in zip(csv.DictReader(f),rows,strict=True):
            check(list(old)==list(new),'UV columns')
            for key,value in new.items():
                check(old[key]==value if isinstance(value,str) else
                      math.isclose(float(old[key]),value,rel_tol=1.e-8),key)
    print('Verified',len(rows),'UV rows')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)

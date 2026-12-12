"""One-sided amplification of an extra undamped harmonic on a family of drives."""
import json
from fractions import Fraction as F
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent
TIMES={12:736000,16:660000,20:606000,24:576000}
SCALE=10**12


def make_envelope(arr):
    # Floor the smallest sample, with a 1% allowance, on closed time blocks.
    # Adjacent blocks share a sample. End before the first post-peak zero.
    if not (np.array_equal(arr[:3,0],[0,24,48]) and arr[-1,0]>736000
            and np.all(np.diff(arr[:,0])>0) and arr[0,5]==0
            and 1.5e-8<arr[1,5]<3e-8 and 1.5e-8<arr[2,5]<1.1e-7
            and np.max(abs(arr[:,3]))<.02 and np.all(arr[:,3]<0)
            and np.all((arr[:,2]>4.69)&(arr[:,2]<4.71))):
        raise ArithmeticError('incoming domain')
    result=[]
    start=2
    for limit in sorted(TIMES.values()):
        last=np.searchsorted(arr[:,0],limit,side='right')-1
        while start<last:
            stop=min(start+100,last)
            low=F(float(min(arr[start:stop+1,5])))*99/100
            result.append([int(arr[stop,0]),int(low*SCALE)])
            start=stop
    return result


def amplification(n,limits):
    # Conservative fixed-point lower bound. Retain the exponential
    # series through degree three, with every matrix entry nonnegative.
    precision=10**36
    x,y=999*precision//1000,0
    before=48
    c=F(n*100,471*452540942)
    for end,u in limits:
        if end>TIMES[n]:break
        t=end-before
        d=(5201000000*F(u,SCALE)-F(n*100,469))/452540942
        if not (c>0 and d>0 and t>0):raise ValueError('positive coefficients')
        z=c*d*t*t
        diag=1+z/2
        off=t*(1+z/6)
        x,y=int(diag*x+c*off*y),int(diag*y+d*off*x)
        before=end
    if not 0<=TIMES[n]-before<25:raise ValueError('last time')
    return before,F(x*x+y*y,precision**2)


def check(i):
    limits=json.loads((ROOT/f'lower{i}.json').read_text())
    doc=json.loads((ROOT/'base/input.json').read_text())
    entry=doc['inputs'][f'{i}-16384']
    if not (5201000000<entry['B']<5202000000 and 452540941<doc['rate']<452540942):
        raise ArithmeticError('constants')
    # Exact integration of the squared linear incident interpolant.
    knots=[(F(s),F(j)) for s,j in entry['incident']]
    total=sum((b-a)*(p*p+p*q+q*q)/3 for (a,p),(b,q) in zip(knots,knots[1:]))
    if not (knots[0][0]==0 and knots[-1][0]>F(17,10000)
            and all(b>a for (a,_),(b,_) in zip(knots,knots[1:]))
            and (total+F(1,10**50))/(1-6*F('.02')*F('.0017'))<F('.014')):
        raise ArithmeticError('input budget')
    if not (F(24,469)*100/452540941<F('1.2e-8')
            and F(5202000000)*F('1.1e-7')/452540941<F('1.3e-6')
            and F('1.3e-6')*48<F('.001')/F('1.001')
            and F('.999')*(5201000000*F('1.5e-8')-F(2400,469))/452540942
            >F('1.2e-8')*F('1.001')):
        raise ArithmeticError('startup')
    floor={12:('.0340','.123'),16:('.100','.446'),20:('.147','.802'),24:('3.48','22.5')}
    for n in TIMES:
        s,r=amplification(n,limits)
        if not (s<452540941*F('.0017') and r*F('1e-62')>F(floor[n][i])>F('.014')):
            raise ArithmeticError((i,n,s,float(r)))
        if n==12 and F('.014')/r >= F(['4.11e-63','1.14e-63'][i]):
            raise ArithmeticError('seed')
        if n==12:
            u=F(limits[-1][1],SCALE)
            if limits[-1][0]!=s or u*u/2 <= F('.0117') or r*F('1e-63')+u*u/2 <= F('.014'):
                raise ArithmeticError('simultaneous kinetic energy')
        print(i,n,s,'energy lower bound at trial seed',float(r/10**62),
              'seed ceiling',float(F('.014')/r))


if __name__=='__main__':
    for j in (0,1):check(j)

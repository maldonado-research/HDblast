"""Recompute finite-grid speed certificates with directed integer arithmetic."""
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
import csv

S=2**40
GRIDS={63:('4.5','1.766','.59'),79:('5','1.681','.50'),95:('5.25','1.642','.46')}

def up(a,b):
    return -(-a//b)

def inverse(d,b):
    # Upper bounds on S A^{-1} for tridiagonal S A with diagonal d, off-diagonal -b.
    for i in range(1,len(d)):
        assert d[i-1]>0
        d[i]-=up(b*b,d[i-1])
    assert d[-1]>0
    R=[[0]*len(d) for _ in d]
    for i in reversed(range(len(d))):
        for j in range(i+1,len(d)):
            R[i][j]=R[j][i]=up(b*R[i+1][j],d[i])
        R[i][i]=up(S*S+(b*R[i][i+1] if i+1<len(d) else 0),d[i])
    return R

def overlap(w,v):
    # Upper bound on S times the four-multiplet Gaussian overlap.
    z=S
    for n,(a,b) in enumerate(zip(w,v),1):
        base=up(4*S*(a+1)*(b+1),(a+b)**2)
        root=isqrt(S*(isqrt(S*base)+1))+1
        z=up(z*root**(n*n),S**(n*n))
    return min(S,z)

def check(N):
    L,G,C=map(F,GRIDS[N])
    m=N//2
    h=L/(m+1)
    y=[i*h for i in range(m+1)]
    b=S/(2*h*h)
    b=int(b)
    pot=[int(S*(v*v-1)//2) for v in y]
    def inv(E,gap):
        d=[2*b+t+z+int(-S*E//1) for t,z in zip(pot,gap)]
        return inverse(d[:0:-1]+d,b)
    inv(F('-.005'),[0]*(m+1))
    for k in range(80):
        g=F(k,8)
        w=[[isqrt(int(S*S*((g*v)**2+n*n)//1)) for n in range(1,5)] for v in y]
        gap=[2*a[0] for a in w]
        R=inv(G*(k+1)/80-C,gap)
        # Apply on positive even vectors by grouping indices j and -j.
        M=[[up(overlap(w[i],w[j])*gap[j]*(R[m+i][m+j]+(R[m+i][m-j] if j else 0)),
               S*S) for j in range(m+1)] for i in range(m+1)]
        v=[S]*(m+1)
        for _ in range(400):
            t=[sum(a*x for a,x in zip(row,v)) for row in M]
            if all(a<S*x for a,x in zip(t,v)):
                break
            v=[up(a,S)+1 for a in t]
        else:
            raise AssertionError((N,k))
    print(N,'all 80 intervals certified')

def root(x):
    return F(isqrt(S*S*x//1),S)

# Each tuple is (reserve, time limit, trial lambda).
TESTS={'centered':[('0','.33','2.1'),('.95','.15','5.2'),('.05','.31','2.3')],
       'offset':[('0','.075','10.5')],
       'control':[('0','.61','.25'),('.05','.51','.8'),('1.6','.15','6.2')]}

def check_states():
    here=Path(__file__).resolve().parent
    with (here.parent/'HDBLAST_ACTIVE_20261230'/'states.csv').open() as f:
        states={r['run']:r for r in csv.DictReader(f)}
    with (here/'speed.csv').open() as f:
        rows=list(csv.DictReader(f))
    grids=dict(pilot=63,time=63,mesh=63,middle=79,shift=79,wide=95)
    assert sorted(r['run'] for r in rows)==sorted(k+'_'+p for k in grids for p in TESTS)
    for r in rows:
        k,p=r['run'].split('_')
        state=states[r['run']]
        N=int(r['N'])
        assert N==grids[k]
        L,G,C=map(F,GRIDS[N])
        assert 0<F(state['ground'])<=G
        Q=F(r['Q'])+F('.001')
        H=F(state['H'])+F('.001')
        assert H>0 and Q>0
        for case in TESTS[p]:
            W,T,l=map(F,case)
            radius=root(Q)+F(1,S)+T*(root(2*(H+W+C))+F(1,S))
            floor=sum(n*n*(root(n*n+l)-n) for n in range(1,5))
            assert floor-l*radius**2>2*(H+W+F('.005')),(r['run'],case)
    print('All 18 supplied preparations pass the stated exclusion tests')

if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    for N in GRIDS: check(N)
    check_states()

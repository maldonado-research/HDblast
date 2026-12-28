"""Exact necessary support tests on the tabulated decimal response coefficients."""
from pathlib import Path
import math,csv
from fractions import Fraction as F
root=Path(__file__).resolve().parent

def inputs(m=512,c=320):
    with (root/'derivatives.csv').open() as f:
        rows=[q for q in csv.DictReader(f) if q['quantity']=='minimum' and
              int(q['cells'])==c and int(q['modes'])==m]
    assert [int(q['n']) for q in rows]==list(range(1,m+1))
    return [(n,F(q['gx'])/(2*n),F(q['gy'])/(2*n),F(q['gN'])/(n*n))
            for n,q in enumerate(rows,1)]

def cumulants(terms,order):
    # Scale each Q by L. All subsequent arithmetic is integral.
    L=math.lcm(*(x.denominator for t in terms for x in t[1:]))
    net=[0]*(order+1)
    for n,a,b,h in terms:
        A,B,H=[int(x*L) for x in [a,b,h]]
        c=[0,0,2*(A*A+B*B)]
        for i in range(1,order-1):
            c.append(2*(H*c[i+1]+sum(math.comb(i,k)*c[k+1]*c[i-k+1] for k in range(1,i))))
        for i in range(2,order+1):
            net[i]+=n*n*c[i]
    return L,net

def minors(L,c,K):
    # moments of W=L sum Q_i over K identical independent fields
    M=[1]
    for i in range(1,len(c)):
        M.append(K*sum(math.comb(i-1,j-1)*c[j]*M[i-j] for j in range(2,i+1)))
    H=[K*L*m+n for m,n in zip(M,M[1:])]
    # Symmetric elimination with exact divisions. Pivots are leading determinants.
    size=(len(H)+1)//2
    A=[[H[i+j] for j in range(size)] for i in range(size)]
    last=1
    for i in range(size):
        d=A[i][i]
        yield d
        if d<=0:
            break
        for j in range(i+1,size):
            for k in range(j,size):
                q,r=divmod(A[j][k]*d-A[j][i]*A[i][k],last)
                assert r==0
                A[j][k]=A[k][j]=q
        last=d

def main():
    assert __debug__
    for m,cells in [(128,320),(256,320),(512,640),(512,320)]:
        t=inputs(m,cells)
        _,x,y,B=t[9]
        assert B<0 and x*x+y*y>0
        L,c=cumulants(t,9 if (m,cells)==(512,320) else 3)
        Kstar=F(c[2],L**2)-F(c[3],L*c[2])
        assert 18<Kstar<19
        print(m,cells,'third-moment threshold',float(Kstar))
    passed={}
    for K in range(1,251):
        for i,d in enumerate(minors(L,c,K)):
            assert d!=0
            if d>0:
                passed.setdefault(i*2+1,K)
        if 9 in passed:
            break
    assert passed=={1:1,3:19,5:56,7:101,9:151}
    print('First K passing each finite test',passed)
if __name__=='__main__':
    main()

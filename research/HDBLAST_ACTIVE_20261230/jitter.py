"""Rational certificates for arbitrary delay laws on a bounded interval.

Treat the stored decimal matrices as exact. No solver or floating point needed.
"""
import csv
from fractions import Fraction as F
from math import factorial,comb
from pathlib import Path

K=24
I=range(4)
freq=(0,-8,4,-4)
zero=(F(0),F(0))


def conj(z):
    return z[0],-z[1]


def mul(a,b):
    return a[0]*b[0]-a[1]*b[1], a[1]*b[0]+a[0]*b[1]


def positive(A,shift=0):
    """Strict positivity of Hermitian A - shift I via realification and LDL."""
    assert all(A[i][j]==conj(A[j][i]) for i in I for j in I)
    m=[[A[i%4][j%4][int((i>=4)!=(j>=4))]*(-1 if i<4<=j else 1)
        -shift*(i==j) for j in range(8)] for i in range(8)]
    for k in range(8):
        if m[k][k]<=0:
            return False
        for i in range(k+1,8):
            f=m[i][k]/m[k][k]
            for j in range(k+1,8):
                m[i][j]-=f*m[k][j]
    return True


def check(r):
    def get(s):
        return F(r[s+'r']),F(r[s+'i'])
    v=[get(f'u{i}') for i in I]
    R=[[get(f'r{i}{j}') if i<=j else conj(get(f'r{j}{i}')) for j in I] for i in I]
    a,b,p=map(F,(r['lo'],r['hi'],r['p']))
    assert 0<a<b<F('0.15') and b<F('.11037') and b-a<=F('0.00000021') and 0<p<1
    tr=sum(R[i][i][0] for i in I)
    assert 0<tr<=1 and abs(tr-F(r['prob']))<F('1e-12') and positive(R)
    B=[[R[2*(i//2)+j%2][2*(j//2)+i%2] for j in I] for i in I]
    l=F(r['minimum'])
    assert l<0 and positive(B,l-F('1e-12')) and not positive(B,l+F('1e-12'))
    powers=[F(0)]*(K+1)
    radius=F(0)
    upper=[[zero]*4 for _ in I]
    errors=[F(0)]*4
    for i in I:
        for j in I:
            w=freq[j]-freq[i]
            c=mul(mul(conj(v[i]),B[i][j]),v[j])
            t=B[i][j]
            re,im=zero
            for k in range(K+1):
                powers[k]+=c[0]
                re+=t[0]
                im+=t[1]
                c=mul(c,(0,w*a/(k+1)))
                t=mul(t,(0,w*b/(k+1)))
            # Taylor integral remainder for exp(i x), for real x.
            radius+=sum(map(abs,c))
            errors[i]+=(1-p)*sum(map(abs,t))
            upper[i][j]=(p*B[i][j][0]+(1-p)*re,p*B[i][j][1]+(1-p)*im)
    # Bernstein control points bound this polynomial everywhere on [0,1].
    controls=[sum(powers[k]*F(comb(j,k),comb(K,k)) for k in range(j+1))+radius
              for j in range(K+1)]
    norm=sum(x*x+y*y for x,y in v)
    # Also certify a usable margin inside the two endpoints.
    assert F('.84')*a>F('.04')
    assert all(z+F('.0038')*norm*F(j*(K-j),K*(K-1))<0 for j,z in enumerate(controls))
    bound=max(controls)
    assert bound+F('1e-9')*sum(x*x+y*y for x,y in v)<0, (r['run'],'lower',float(bound))
    # Bound operator norm by the maximum absolute row sum for Hermitian error.
    assert positive(upper,max(errors)+F('1e-9')), (r['run'],'upper')
    return bound


def verify(path):
    with Path(path).open() as f:
        data=list(csv.DictReader(f))
    assert data and len({r['run'] for r in data})==len(data)
    largest=max(check(r) for r in data)
    print(len(data),'exact spread brackets. Worst witness upper bound',float(largest))
    return [r['run'] for r in data]


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    verify(Path(__file__).with_name('pairs.csv'))

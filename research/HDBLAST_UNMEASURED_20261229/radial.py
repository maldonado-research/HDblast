"""Check the full one-step image of every radial input, including all leakage."""
from pathlib import Path
import sys
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from vertex import build
from funding import square,potential


def check(data):
    E,V,R,ids=data
    t=np.array(list(ids))
    idx=list(ids.values())
    mats=[]
    for n,j in enumerate(t.T,1):
        a=np.arange(j.max()//2+5)
        link=2*np.sqrt((a[:-1]+1)*(a[:-1]+n*n/2))
        Q=(np.diag(4*a+n*n)+np.diag(link,-1)+np.diag(link,1))/(2*n)
        mats.append([np.linalg.matrix_power(Q,i)[np.ix_(j//2,j//2)] for i in range(5)])

    def evaluate(poly):
        return sum(float(c)*mats[0][i]*mats[1][j]*mats[2][k]
                   for (i,j,k),c in poly.items())

    v=V[:,idx]
    r=R[:,idx]
    for poly,actual in [(potential(),v[idx]),(square(),v.T@v+r.T@r)]:
        target=evaluate(poly)
        error=np.max(abs(target-actual.toarray())/(1+abs(target)))
        print('Radial matrix test',E[-1],len(ids),len(poly),error)
        assert error<1.e-8
    assert np.max(abs(R[:,E<=E[-1]-12]).toarray())==0
    return E,V,R,ids


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    for cut in [24,32,40]:
        check(build(cut))

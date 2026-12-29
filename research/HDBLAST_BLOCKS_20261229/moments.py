"""Number polynomials via small Jacobi matrices in the reference radial basis."""
import csv
from pathlib import Path
import numpy as np
from scipy.special import roots_genlaguerre,eval_genlaguerre,gammaln
root=Path(__file__).resolve().parent


def moment_row(wave,u,key,stage):
    a=wave.basis(u,True).reshape(wave.N,*wave.dims)
    axes=[]
    for n,m in enumerate(wave.dims,1):
        f=wave.rad[n-1][3]
        j=np.arange(m+3)
        d=n*n
        side=(n/f-f/n)/2*np.sqrt((j[:-1]+1)*(j[:-1]+d/2))
        T=np.diag((2*j+d/2)*(n/f+f/n)/2-d/2)+np.diag(side,1)+np.diag(side,-1)
        ev,vec=np.linalg.eigh(T)
        axes.append(ev)
        a=np.moveaxis(np.moveaxis(a,n,-1)@vec[:m],-1,n)
        # Independent check at operator level by overlaps to high free count.
        h=np.arange(180)
        s,w=roots_genlaguerre(210,d/2-1)
        def radial(index,v):
            i=index[:,None]
            return (-1.)**i*np.exp((gammaln(i+1)-gammaln(i+d/2))/2)*eval_genlaguerre(i,d/2-1,s*2*v/(n+f))
        mat=((2*np.sqrt(n*f)/(n+f))**(d/2))*(radial(h,n)*w)@radial(j[:m],f).T
        for k in range(1,5):
            power=np.linalg.matrix_power(T,k)[:m,:m]
            defect=np.linalg.norm(power-(mat.T*(2*h)**k)@mat,ord=2)
            assert defect<2.e-10*np.linalg.norm(power,ord=2),(n,k,defect)
    x,t,z=np.ix_(*axes)
    p=np.sum(abs(a)**2,axis=0)
    def mean(q):
        return np.sum(p*q)
    F=mean((1+x)*(9+z)*t*(t-2)/12)
    I=mean(x*z*(t+4)*(t+6)/12)
    with (root.parent/'HDBLAST_PROBE_20261229'/'correlations.csv').open() as f:
        r,=[v for v in csv.DictReader(f) if v['run']==key+'_150' and v['stage']==stage]
    assert abs(F-float(r['forward']))<1.e-6 and abs(I-float(r['reverse']))<1.e-6
    return dict(run=key,stage=stage,X=mean((x+1)*t*z),Y=mean(2*(x+1)*z*(z-2)/11),
                J=mean((3*x+t+z)**2*(t+2)*(t+4)/4),F=F,I=I)

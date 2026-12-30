"""Build a local two-qubit projection and look for bounds on tolerable delay spread."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import root, brentq

here=Path(__file__).resolve().parent
labels=range(4)
delta=np.subtract.outer([0,-8,4,-4],[0,-8,4,-4])


def projection(n,f,m):
    """Rows are physical radial vacuum and first pair in reference coordinates."""
    D=n*n/2
    alpha=.5*(np.sqrt(f/n)+np.sqrt(n/f))
    beta=.5*(np.sqrt(n/f)-np.sqrt(f/n))
    # Keep one extra vacuum coefficient before acting with the pair creator.
    k=np.arange(m+1)
    a=alpha**(-D)*np.r_[1.,np.cumprod(-beta/alpha*np.sqrt((k[1:]-1+D)/k[1:]))]
    S=np.diag(2*np.sqrt(k[1:]*(k[1:]-1+D)),1)
    A=alpha**2*S.T+beta**2*S+np.diag(alpha*beta*(4*k+2*D))
    return np.array([a,A@a/(2*np.sqrt(D))])[:,:m]


def state(q,f,g):
    h,b,c,d,e=q.shape
    w=q.transpose(2,4,0,1,3).reshape(c*e,-1)
    v=np.kron(projection(2,f,c),projection(4,g,e))@w
    return (v@v.conj().T)/np.vdot(w,w).real


def pt(r):
    return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)


def row(key,r):
    B=pt(r)
    def form(x,p):
        Y=B*np.exp(-1j*delta*x)
        val,V=np.linalg.eigh(p*B+(1-p)*Y)
        u=V[:,0]
        return val[0],(u.conj()@(B-Y)@u).real,u
    def fun(z):
        return form(*z)[:2]
    result=root(fun,(.08,.5),tol=1.e-12)
    x,p=result.x
    assert max(map(abs,fun(result.x)))<1.e-10 and 0<x<.15 and 0<p<1
    a=x-1.e-7
    u=form(a,brentq(lambda y:form(a,y)[1],0.,1.))[2]
    ans=dict(run=key,prob=r.trace().real,minimum=np.linalg.eigvalsh(B)[0],
             lo=f'{x-1.e-7:.10f}',hi=f'{x+1.e-7:.10f}',p=f'{p:.14f}')
    def put(k,z):
        ans[k+'r']=f'{z.real:.16f}'
        ans[k+'i']=f'{z.imag:.16f}'
    for i in labels:
        put('u'+str(i),u[i])
        for j in range(i,4):
            put(f'r{i}{j}',r[i,j] if i!=j else r[i,j].real)
    return ans


def generate(folder,output):
    with (output/'states.csv').open() as f:
        rows=[]
        for r in csv.DictReader(f):
            key=r['run']
            q=np.load(folder/(key+'.npy'),allow_pickle=False)
            rows.append(row(key,state(q,float(r['f2']),float(r['f4']))))
    with (output/'pairs.csv').open('w') as f:
        writer=csv.DictWriter(f,rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit('python3 -IB pairs.py CACHE OUTPUT')
    generate(Path(sys.argv[1]),Path(sys.argv[2]))

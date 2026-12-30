"""Independent Laguerre overlaps, jitter tests and optional direct replay on state arrays."""
from pathlib import Path
import csv
import ast
import sys
import numpy as np
from scipy.special import eval_genlaguerre,gammaln,roots_genlaguerre

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import pairs


def radial(n,f,m):
    # Coordinate-space integral, x=(n+f) r^2/2. Weight x^(D-1) exp(-x).
    D=n*n/2
    x,w=roots_genlaguerre(m+3,D-1)
    def vectors(dim,s):
        k=np.arange(dim)
        norm=(-1.)**k*np.exp(.5*(gammaln(k+1)-gammaln(k+D)))
        return norm[:,None]*eval_genlaguerre(k[:,None],D-1,x*(2*s/(n+f)))
    return (2*np.sqrt(n*f)/(n+f))**D*(vectors(2,n)*w)@vectors(m,f).T


def matrix(r):
    def entry(k):
        return complex(float(r[k+'r']),float(r[k+'i']))
    a=np.array([[entry(f'r{i}{j}') if i<=j else entry(f'r{j}{i}').conjugate()
                 for j in range(4)] for i in range(4)])
    return a,np.array([entry('u'+str(j)) for j in range(4)])


def delay_check(r,R,u):
    # Local time phases in the original basis. Transpose only after averaging.
    def block(t):
        v=np.exp(-1j*np.outer(t,[0,8,4,12]))
        A=v[:,:,None]*R*v[:,None,:].conj()
        return np.block(
            [[A[:,i:i+2,j:j+2].swapaxes(1,2) for j in (0,2)] for i in (0,2)])
    B=block(np.linspace(0.,float(r['lo']),501))
    assert np.max((u.conj()@B@u).real)<0
    assert abs(np.linalg.eigvalsh(B[0])[0]-float(r['minimum']))<1.e-12
    X,Y=block([0.,float(r['hi'])])
    p=float(r['p'])
    assert np.linalg.eigvalsh(p*X+(1-p)*Y)[0]>0
    # Search again from just the stored matrix.
    again=pairs.row(r['run'],R)
    assert abs(float(again['lo'])-float(r['lo']))<2.e-9


def verify(cache):
    def rows(file):
        with (here/file).open() as stream:
            return list(csv.DictReader(stream))
    module=ast.parse((here/'launch.py').read_text())
    grids=next(ast.literal_eval(n.value) for n in module.body
               if isinstance(n,ast.Assign) and getattr(n.targets[0],'id','')=='grids')
    inputs=rows('states.csv')
    for s,r in zip(inputs,rows('pairs.csv'),strict=True):
        assert s['run']==r['run']
        R,u=matrix(r)
        delay_check(r,R,u)
        tag=s['run'].split('_')[0]
        _,N,_,dims,_,_=grids[tag]
        projectors=[]
        for n in (2,4):
            f=float(s[f'f{n}'])
            m=dims[n-1]
            P=radial(n,f,m)
            assert np.max(abs(P-pairs.projection(n,f,m)))<1.e-12
            projectors.append(P)
        if cache:
            a=np.load(Path(cache)/(s['run']+'.npy'),allow_pickle=False)
            assert a.shape==(N,*dims) and abs(np.linalg.norm(a)-1)<1.e-9
            v=np.einsum('abcde,ic,je->ijabd',a,*projectors,optimize=True).reshape(4,-1)
            assert np.max(abs(v@v.conj().T-R))<1.e-10
    print('Checked Laguerre integrals and jitter intervals for',len(inputs),'states')
    if cache:
        print('Raw-array projected states match')
        import high
        high.check(here/'odd_gram.csv',cache)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)>2:
        raise SystemExit('python3 -IB verify.py [CACHE]')
    verify(sys.argv[1] if len(sys.argv)>1 else None)

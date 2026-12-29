"""Finite-area count response. Run with one BLAS thread."""
import csv,sys
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import expm_multiply

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from invariant import build,basis
areas=np.arange(1,7)/20


def read(file):
    with (root/file).open() as f:
        return list(csv.DictReader(f))


def inputs():
    raw=defaultdict(lambda:defaultdict(dict))
    for r in read('weights.csv'):
        a,b,c=[int(r['t'+str(i)]) for i in range(1,4)]
        if a+b+c<=44:
            raw[a+b+c,a+2*b+3*c][r['run'],r['stage']][a,a]=float(r['p'])
    for file in ['cross.csv','high.csv']:
        for r in read(file):
            n,e=int(r['N']),int(r['E'])
            if n<=44:
                raw[n,e][r['run'],r['stage']][int(r['left']),int(r['right'])]=float(r['re'])
    return raw


def run():
    raw=inputs()
    checks={(int(r['N']),int(r['E']),float(r['theta']),int(r['left']),int(r['right']),int(r['t1'])):
            float(r['value']) for r in read('cartesian_blocks.csv')}
    totals=defaultdict(lambda:np.zeros((len(areas),2)))
    errors=np.zeros(6)
    blocks=dims=largest=0
    for N,E in sorted(raw):
        if N>30 and sum(len(basis(3*N-E-2*a,E-2*N+a)) for a in range(N+1))>2000:
            continue
        K,L,R,ini,sl=build(N,E)
        blocks+=1
        dims+=K.shape[0]
        largest=max(largest,K.shape[0])
        s=len(ini)
        assert len(raw[N,E])==12
        ds=np.array([[[u[min(a,b),max(a,b)] for b in ini] for a in ini] for u in raw[N,E].values()])
        assert np.linalg.eigvalsh(ds).min()>-1.e-13
        shift=np.array([(-1)**(a//2) for a in ini])
        mats=[ds,ds*np.eye(s),ds*shift[:,None]*shift[None,:]]
        projected=np.zeros((len(areas),2,s,s))
        if K.nnz:
            def act(A,B,end):
                return expm_multiply(A,B,start=0,stop=end,num=7,traceA=0.)[1:]
            a=act(K,R,.3)
            b=act(-K.T,L,.3)
            echo=act(K,R,.6)
        for j,theta in enumerate(areas):
            x,y,z=(a[j],b[j],echo[j]) if K.nnz else (R,L,R)
            h=np.array([y[u].T@x[u] for u in sl.values()])
            odd=sum([w for t,w in zip(sl,h) if t%2],np.zeros((s,s)))
            net=sum(t*w for t,w in zip(sl,h))-np.diag(ini)
            projected[j]=odd,net
            tests=[abs(h.sum(axis=0)-np.eye(s)).max(),
                   abs(h-h.transpose(0,2,1)).max(),max(0,-np.linalg.eigvalsh(h).min()),
                   abs(2*odd+L.T@z-np.eye(s)).max(),0.,0.]
            if N<=8 and theta in (.15,.30):
                for t,w in zip(sl,h):
                    for i,f in enumerate(ini):
                        for k in range(i,s):
                            ref=checks.pop((N,E,theta,f,ini[k],t),0.)
                            tests[4]=max(tests[4],abs(w[i,k]-ref))
            if N>=4 and E==N+4:
                v=np.sqrt([6*(N-3),4*(N-2)])
                ref=np.outer(v,v)*np.sin(np.linalg.norm(v)*theta)**2/(v@v)
                tests[5]=abs(odd-ref).max()
            errors=np.maximum(errors,tests)
            assert max(tests)<2.e-8,(N,E,theta,tests)
        for mode,mat in zip(['prepared','dephased','shifted'],mats):
            obs=np.einsum('pij,tzij->ptz',mat,projected)
            for key,p in zip(raw[N,E],obs):
                totals[*key,mode,N]+=p
        if E==3*N:
            print(N,blocks,dims,largest,errors,flush=True)
    assert np.max(np.abs(list(checks.values())),initial=0.)<5.e-13
    print('blocks, dimension sum, maximum dimension and errors',blocks,dims,largest,errors)
    for (key,stage,mode,n),data in sorted(totals.items()):
        for theta,(odd,delta) in zip(areas,data):
            yield dict(run=key,stage=stage,mode=mode,N=n,theta=theta,odd=odd,delta=delta)


if __name__=='__main__':
    assert __debug__
    rows=list(run())
    if '--write' in sys.argv:
        with (root/'counts.csv').open('w',newline='') as f:
            out=csv.DictWriter(f,rows[0],lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    for a,b in zip(rows,read('counts.csv'),strict=True):
        for k,v in a.items():
            if k in ('odd','delta'):
                assert abs(v-float(b[k]))<1.e-11
            else:
                assert str(v)==b[k]
    print(len(rows),'contributions verified')

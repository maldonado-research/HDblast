"""Free quadrature moments of the released states. Supply a launch.py cache."""
import csv
from itertools import product
from pathlib import Path
import sys

import numpy as np

root=Path(__file__).resolve().parent
probe=root.parent/'HDBLAST_PROBE_20261229'
sys.path.insert(0,str(probe))
from tower import Tower,Rebased

tags=('three','adapt','large','full')
grids={'three':(95,5.25,(12,9,9)),'adapt':(95,5.25,(12,9,9)),
       'large':(127,6.,(16,12,12)),'full':(127,6.,(18,14,16))}
powers=sorted({p for p in product(range(5),repeat=3) if 0<sum(p)<=4} |
              {(r//2,j,k) for r in (2,4) for j in range(r+1) for k in range(3*r//2-j+1)})


def transform(coeff,wave,s):
    a=coeff
    grids=[]
    for n,m in enumerate(wave.dims,1):
        d=n*n
        f=wave.rad[n-1][3]
        j=np.arange(m+3)
        u=(np.cos(n*s)-1j*(f/n)*np.sin(n*s))/(2*f)**.5
        link=2*np.sqrt((j[:-1]+1)*(j[:-1]+d/2))
        jac=np.diag(4*j+d)+np.diag(link,1)+np.diag(link,-1)
        val,vec=np.linalg.eigh(jac)
        val*=abs(u)**2
        U=vec.T*(u/u.conjugate())**j
        # Direct quadrature powers from coordinate, momentum and dilation operators.
        q=jac/(2*f)
        p=f*(np.diag(4*j+d)-np.diag(link,1)-np.diag(link,-1))/2
        qp=1j*(np.diag(link,-1)-np.diag(link,1))
        c,b=np.cos(n*s),np.sin(n*s)/n
        T=c*c*q+b*b*p+c*b*qp
        for k in range(1,7):
            exact=np.linalg.matrix_power(T,k)[:m,:m]
            check=(U[:,:m].conj().T*val**k)@U[:,:m]
            assert np.linalg.norm(exact-check)<3.e-12*np.linalg.norm(exact)
        a=np.moveaxis(np.moveaxis(a,n,-1)@U[:,:m].T,-1,n)
        grids.append(val)
    w=np.sum(abs(a)**2,axis=0)
    assert abs(w.sum()-1)<1.e-10
    P=[np.array([g**k for k in range(7)]) for g in grids]
    data=np.einsum('ijk,ri,sj,tk->rst',w,*P,optimize=True)
    return np.array([data[p] for p in powers])


def extract(wave,state,key,stage):
    a=wave.basis(state,True).reshape(wave.N,*wave.dims)
    a/=np.linalg.norm(a)
    num=45
    terms=np.array([transform(a,wave,s) for s in np.arange(num)*np.pi/num])
    coeff=np.fft.rfft(terms,axis=0)/num
    for j,p in enumerate(powers):
        order=sum(n*i for n,i in enumerate(p,1))
        assert abs(coeff[order+1:,j]).max()<5.e-13*abs(coeff[0,j])
        coeff[order+1:,j]=0.
    for delay in (.073,.271):
        expected=transform(a,wave,delay)
        phase=np.exp(2j*delay*np.arange(len(coeff)))
        phase[1:]*=2
        np.testing.assert_allclose((phase@coeff).real,expected,atol=2.e-10,rtol=2.e-10)
    for j,p in enumerate(powers):
        for k in range(sum(n*i for n,i in enumerate(p,1))+1):
            yield dict(run=key,stage=stage,i=p[0],j=p[1],k=p[2],h=k,
                       real=coeff[k,j].real,imag=coeff[k,j].imag)


def calculate(cache,selected):
    for tag in selected:
        cls=Tower if tag=='three' else Rebased
        wave=cls(10,*grids[tag])
        for b,stage in [(0,'pulse'),(1,'pulse'),(1,'ground')]:
            key=f'B10b{b}_{tag}'
            state=np.load(cache/(key+('p' if stage=='pulse' else 'z')+'final.npy'))
            yield from extract(wave,state,key,stage)
            print(key,stage,'quadrature moments checked',flush=True)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)<2:
        raise SystemExit('python3 -IB kick_source.py CACHE [three adapt large full] [--write]')
    selected=[k for k in tags if k in sys.argv[2:]] or list(tags)
    rows=list(calculate(Path(sys.argv[1]),selected))
    filename=root/'kick_moments.csv'
    if '--write' in sys.argv:
        assert selected==list(tags)
        with filename.open('w',newline='') as f:
            table=csv.DictWriter(f,rows[0],lineterminator='\n')
            table.writeheader()
            table.writerows(rows)
    with filename.open() as f:
        saved=[r for r in csv.DictReader(f) if r['run'].split('_')[1] in selected]
    for x,y in zip(rows,saved,strict=True):
        for k,v in x.items():
            if k in ('real','imag'):
                assert abs(v-float(y[k]))<2.e-7*(1+abs(v))
            else:
                assert str(v)==y[k]
    print(len(rows),'Fourier entries matched')

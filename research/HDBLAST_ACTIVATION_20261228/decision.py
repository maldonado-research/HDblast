"""Equal-prior optimal pure-state and energy-conserving tests at R=4."""
import csv,sys
from pathlib import Path
from functools import lru_cache
import numpy as np

root=Path(__file__).resolve().parent
J=2500
ref='320_512_1'
settings=(ref,'640_512_1','320_256_1','320_512_2')

def load(path):
    data={}
    with path.open() as f:
        for row in csv.DictReader(f):
            a=data.setdefault((row['src'],row['case']),[])
            assert len(a)+1==int(row['n'])
            a.append(complex(float(row['x']),float(row['y'])))
    return {k:np.array(v) for k,v in data.items()}

def coeff(a,b):
    # The ratio convention of the evolution has <c c> proportional to z*.
    n=np.arange(1.,len(a)+1)
    c=np.zeros(J+1,dtype=complex)
    f=np.zeros_like(c)
    f[0]=np.exp(.25*n**2@(np.log1p(-abs(a)**2)+np.log1p(-abs(b)**2)))
    for k,q in enumerate(a*b.conj(),1):
        c[k::k]+=(k**3/2)*q**np.arange(1,J//k+1)
    for i in range(1,J+1):
        f[i]=np.dot(c[1:i+1],f[i-1::-1])/i
    return f

def logF(a,b):
    w=(1-abs(a)**2)*(1-abs(b)**2)
    return -.5*np.arange(1.,len(a)+1)**2@np.log1p(abs(a-b)**2/w)

def tail(a):
    n=np.arange(1.,len(a)+1)
    q=abs(a)**2
    t=.02
    assert max(q*np.exp(t*n))<1
    return np.exp(-t*(J+1)+.5*n**2@(np.log1p(-q)-np.log1p(-q*np.exp(t*n))))

def solve(inp,key):
    data=load(inp/f'phases_{key}.csv')
    c,m,h=map(int,key.split('_'))
    assert len(data)==8 and all(len(a)==m and max(abs(a))<1 for a in data.values())
    @lru_cache(None)
    def measure(which):
        a=data[which]
        p=coeff(a,a)
        assert max(abs(p.imag))<1.e-13 and min(p.real)>=0 and abs(p.real.sum()-1)<2.e-12
        return p.real
    for label in ['nominal','lower','middle','upper']:
        for cause in ([label,'nominal'] if label!='nominal' else [label]):
            A,B=('A',cause),('B',label)
            a,b=data[A],data[B]
            p,q=measure(A),measure(B)
            g=coeff(a,b)
            delta=max(abs(g)-np.sqrt(p*q))
            assert delta<2.e-13,delta
            logf=logF(a,b)
            assert abs(abs(g.sum())**2-np.exp(logf))<2.e-12
            disc=(p+q)**2-4*abs(g)**2
            assert min(disc)>-1.e-13
            # The vacuum block has rank one in the common vacuum basis.
            disc[0]=(p[0]-q[0])**2
            pure=.5*(1+np.sqrt(-np.expm1(logf)))
            resolved=.5*(1+np.sqrt(-np.expm1(logF(abs(a),abs(b)))))
            twirl=.5+.25*np.sqrt(disc.clip(0)).sum()
            energy=.5+.25*abs(p-q).sum()
            assert energy<=twirl+1.e-10 and max(twirl,resolved)<=pure+1.e-10
            yield dict(cells=c,modes=m,refine=h,A=cause,B=label,energy=energy,
                       number_bound=resolved,twirled=twirl,pure=pure,logF=logf,
                       tail=max(tail(a),tail(b)),closure=abs(abs(g.sum())**2-np.exp(logf)))

def main():
    assert __debug__
    gen='--write' in sys.argv
    inp=Path(sys.argv[1]) if gen else root
    if '--probe' in sys.argv:
        for row in solve(Path(sys.argv[1]),ref):
            print(row['A'],row['B'],*(round(row[k],8) for k in ('energy','number_bound','twirled','pure')),row['tail'])
        return
    rows=[row for key in settings for row in solve(inp,key)]
    if gen:
        with (root/'limits.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0],lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with (root/'limits.csv').open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k in a:
                if k in ('A','B'):
                    assert a[k]==b[k]
                else:
                    assert np.isclose(a[k],float(b[k]),rtol=1.e-7,atol=2.e-11),(k,a[k],b[k])
    print(len(rows),'pure, phase averaged and energy tests passed')
if __name__=='__main__':
    main()

"""Cross-check the common-threshold rows without importing decision.py."""
import csv
import math
from pathlib import Path
import numpy as np

L = 4096
W = np.exp(2j*np.pi*np.arange(L)/L)
grids = ('320_512_1', '640_512_1', '320_256_1', '320_512_2')
cases = ('nominal', 'lower', 'middle', 'upper')
if not __debug__:
    raise SystemExit('Run with assertions enabled')


def read(path, case, m):
    data = np.genfromtxt(path, delimiter=',', names=True, encoding='utf-8', dtype=None)
    rows = data[data['case']==case]
    assert len(set(rows['r'])) == 1
    out = []
    for src in 'AB':
        row = rows[rows['src']==src]
        assert np.array_equal(row['n'],np.arange(1,m+1))
        z = row['x']+1j*row['y']
        assert np.all(abs(z)<1)
        out.append(z)
    return out


def blocks(a,b):
    """Evaluate the root-of-unity product in batches. Extract J mod L."""
    exponent = np.zeros(L, dtype=complex)
    for start in range(0,len(a),32):
        end = min(start+32,len(a))
        n = np.arange(start+1,end+1)[:,None]
        z,w = a[start:end,None],b[start:end,None]
        t = z*w.conj()*W[(n*np.arange(L))%L]
        # log|1-t|^2 via log1p retains tiny terms at large mode numbers.
        logmag = np.log1p(-abs(z)**2)+np.log1p(-abs(w)**2)-np.log1p(abs(t)**2-2*t.real)
        arg = np.arctan2(t.imag,1-t.real)
        exponent += np.sum(n*n*(logmag+2j*arg)/4,axis=0)
    return np.fft.fft(np.exp(exponent))/L


def wrap_bound(z):
    n = np.arange(1,len(z)+1)
    r = abs(z)**2
    t = .02
    assert np.max(r*np.exp(n*t))<1
    return np.exp(-t*L+np.sum(n*n/2*np.log1p(r*np.expm1(t*n)/(1-r*np.exp(t*n)))))


def affinity(a,b):
    """Sum pair-count Bhattacharyya coefficients using the binomial series."""
    logu = []
    for n,(x,y) in enumerate(zip(abs(a),abs(b),strict=True),1):
        h = n*n/2
        q = x*y
        term = 1.
        series = []
        for k in range(1,4097):
            term *= q*(k+h-1)/k
            series.append(term)
            upper = q*max(1.,(k+h)/(k+1))
            if upper<1 and term*upper/(1-upper)<1.e-22:
                break
        else:
            raise AssertionError('pair-count sum did not converge')
        logu.append(h/2*(math.log1p(-x*x)+math.log1p(-y*y))+math.log1p(math.fsum(series)))
    return math.exp(math.fsum(logu))


def optimal(p,q,g):
    """Use the two-dimensional span of each pair, with an arbitrary block phase."""
    assert np.max(abs(g)-np.sqrt(p*q))<1.e-12
    den = np.sqrt(p*q)
    cosine = np.minimum(np.divide(abs(g),den,out=np.zeros_like(den),where=den>0),1.)
    sine = np.sqrt((1-cosine)*(1+cosine))
    # Two equal-weight subnormalized projectors, with global 1/2 prior omitted.
    v = np.stack([cosine,sine],axis=-1)
    op = -q[:,None,None]*v[:,:,None]*v[:,None,:]
    op[:,0,0] += p
    return .5+np.abs(np.linalg.eigvalsh(op)).sum()/4


def evaluate(a,b):
    assert max(wrap_bound(a),wrap_bound(b))<1.e-22
    p,q,g = blocks(a,a),blocks(b,b),blocks(a,b)
    for u in (p,q):
        assert max(abs(u.imag))<1.e-12 and min(u.real)>-1.e-12
        assert abs(u.sum()-1)<1.e-12
    p,q = np.maximum(p.real,0),np.maximum(q.real,0)
    # The vacuum and first pair each span one direction in the even support.
    assert np.max(abs(abs(g[:2])-np.sqrt(p[:2]*q[:2])))<1.e-12
    mag = abs(g)
    mag[:2] = np.sqrt(p[:2]*q[:2])
    one = np.ones(1)
    stats = dict(pure=optimal(one,one,np.array([g.sum()])),
                 twirled=optimal(p,q,mag),
                 energy=np.maximum(p,q).sum()/2,
                 number_bound=optimal(one,one,np.array([affinity(a,b)])))
    return stats,g


def test(a,b):
    scores,g = evaluate(a,b)
    n = np.arange(1,len(a)+1)
    ta,tb = math.sqrt(2)/7,math.sqrt(3)/3
    A,B = a*np.exp(2j*n*ta),b*np.exp(2j*n*tb)
    shifted,h = evaluate(A,B)
    # Two noncommensurate shifts need not land on the Fourier sampling grid.
    assert np.max(abs(g*np.exp(2j*(ta-tb)*np.arange(L))-h))<1.e-12
    for key in ('energy','twirled','number_bound'):
        assert abs(scores[key]-shifted[key])<1.e-9,(key,scores,shifted)
    assert abs(scores['pure']-shifted['pure'])>1.e-3
    return scores


def examples():
    # Orthogonal sign states in two equal-weight Fock configurations.
    rho = np.array([[.5,.5],[.5,.5]])
    sigma = np.array([[.5,-.5],[-.5,.5]])
    for labels,expected in [([0,2],.5),([4,4],1.)]:
        keep = np.equal.outer(labels,labels)
        exact = .5+np.linalg.norm((rho-sigma)*keep,ord='nuc')/4
        groups = [np.array(labels)==k for k in sorted(set(labels))]
        p = np.array([rho.diagonal()[g].sum() for g in groups])
        overlaps = np.array([sigma[0,g].sum() for g in groups])
        assert optimal(p,p,overlaps)==expected and abs(exact-expected)<1.e-14
        assert np.array_equal(rho.diagonal(),sigma.diagonal())


def main():
    examples()
    root = Path(__file__).resolve().parent
    with (root/'limits.csv').open() as f:
        rows = [row for row in csv.DictReader(f) if row['A']==row['B']]
    assert len(rows)==len(grids)*len(cases)
    err = 0.
    for grid in grids:
        for label in cases:
            ref, = [r for r in rows if '_'.join(r[k] for k in ('cells','modes','refine'))==grid
                    and r['B']==label]
            a,b = read(root/f'phases_{grid}.csv',label,int(ref['modes']))
            scores = test(a,b)
            for key,v in scores.items():
                diff = abs(v-float(ref[key]))
                assert diff<1.e-9,(grid,label,key,diff)
                err=max(err,diff)
    print(len(rows),'common-threshold cases passed, maximum absolute difference',format(err,'.3g'))


if __name__=='__main__':
    main()

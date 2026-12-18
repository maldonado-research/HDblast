"""Optimal incoming wave with a finite energy interval in the common lattice."""
import csv
from math import atan, pi, sqrt, isclose
from pathlib import Path
import sys
import warnings
from scipy.special import roots_legendre
from scipy.integrate import IntegrationWarning, quad
sys.path.insert(0, str(Path(__file__).resolve().parent))
from width import profile, d, a, A, c, alpha, gamma


def weights(h):
    E,delta=alpha*h*h,3*gamma*h**3
    assert 0<E-delta<E+delta<a/3
    m=[]
    for split in [h,0.]:
        def integrand(x):
            return delta*profile(E+delta*x,split)
        value,err=quad(integrand,-1,1,points=[0],epsabs=1.e-13,epsrel=1.e-10)
        assert err<1e-9*value
        u,w=roots_legendre(64)
        assert abs(value-sum(v*integrand(t) for v,t in zip(w,u)))<2e-10*value
        m.append(value)
    target=2*atan(3)/(pi*A)
    matched=6*gamma*d*c*h*h/(pi*a**1.5*A**2*sqrt(alpha))
    return [h,E,2*delta,*m,m[0]/target,m[1]/matched,1/(sqrt(2)*delta)]


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    warnings.simplefilter("error",IntegrationWarning)
    here=Path(__file__).parent
    with (here/'width.csv').open() as f:
        original=list(csv.DictReader(f))
    rows=[weights(float(line['split'])) for line in original]
    assert len(rows)==5 and all(0<r[4]<r[3]<1 for r in rows)
    assert max(abs(r-1) for r in rows[-1][5:7])<2.e-5
    for row,prior in zip(rows,original):
        assert isclose(row[3],float(prior['peak_mass']),rel_tol=1e-10)
        print(*row)
    table=here/'focus.csv'
    if sys.argv[1:]==['--write']:
        with table.open('w') as f:
            writer=csv.writer(f,lineterminator='\n')
            writer.writerow('h center full_width split_max matched_max split_ratio matched_ratio half_peak_time_bound'.split())
            writer.writerows(rows)
    else:
        assert not sys.argv[1:]
        with table.open() as f:
            saved=list(csv.reader(f))[1:]
        assert len(saved)==len(rows)
        for row,ref in zip(rows,saved):
            assert len(ref)==len(row)
            assert all(isclose(x,float(y),rel_tol=1e-8) for x,y in zip(row,ref))


if __name__=='__main__':
    main()

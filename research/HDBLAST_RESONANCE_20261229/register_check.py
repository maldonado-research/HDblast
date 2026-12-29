"""Check controller witnesses and strict exclusion at every smaller cap without SciPy."""
from pathlib import Path
from math import fsum, isclose
import cmath
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from triplets import records, one_homogeneous, UNIT, label, transform

here = Path(__file__).resolve().parent


def verify(t, r, goal, c):
    L = float(t['eta'])
    z = complex(float(t['z1_real']),float(t['z1_imag']))
    M = int(t['grid'].split('_')[1])
    a,b = float(t['control_original']),float(t['control_flipped'])
    top = len(c)+2
    assert top*2 == int(r['cap' if goal=='ratio' else 'match_cap'])
    assert isclose(fsum(abs(v)**2 for v in c),1.,abs_tol=1e-12,rel_tol=1e-12)
    S = [L*transform(3,k*L)*cmath.exp(-1j*k*L) for k in range(top+2)]
    W = [2*one_homogeneous(k,M)/(3*UNIT**2*(1-abs(z)**2)) for k in range(top+2)]
    # Direct probabilities. Sum over all final register energies and triplets.
    vec = [0j]*3+c+[0j]
    positive,negative = [],[]
    for k in range(4,top+2):
        for p in range(top-k+2):
            v = S[k]*vec[p+k]
            w = S[k-1]*vec[p+k-1]*z.conjugate()
            positive.append(W[k]*abs(v+w)**2)
            negative.append(W[k]*abs(v-w)**2)
    x,y = fsum(positive),fsum(negative)
    if goal=='match':
        assert .9 < x/a < 1.1 and .9 < y/b < 1.1
        assert isclose(x/a,float(r['original_fraction']),rel_tol=1e-10)
        assert isclose(y/b,float(r['flipped_fraction']),rel_tol=1e-10)
        w = float(r['excluded_w'])
        intercept = .9*b + w*(.9 if w>=0 else 1.1)*a
        assert intercept>0
    else:
        assert y/x > b/a
        assert isclose(y/x,float(r['ratio']),rel_tol=1e-10)
        w = -b/a
        intercept = 0.
    # Check that intercept I - (Y+w X) is positive definite on the
    # preceding active ladder. Work directly with the unnormalized forms.
    pivot = 1.
    for k in range(3,top):
        d = fsum((W[j]+abs(z)**2*W[j+1])*abs(S[j])**2 for j in range(3,k+1))
        off = abs(z*sum(W[j]*S[j]*S[j-1].conjugate() for j in range(4,k+1)))
        pivot = intercept-(1+w)*d - ((1-w)*off)**2/pivot
        assert pivot > 1.e-12*max(d,intercept)
    return x,y


def main():
    states = {}
    for r in records(here/'register.csv'):
        c = states.setdefault((label(r),r['goal']),[])
        assert int(r['energy'])==2*len(c)+6
        c.append(complex(float(r['re']),float(r['im'])))
    items = records(here/'battery.csv')
    assert len(states)==2*len(items)==64
    for t,r in zip(records(here/'triplets.csv'),items,strict=True):
        assert label(t)==label(r)
        for goal in ['ratio','match']:
            verify(t,r,goal,states.pop((label(t),goal)))
    assert not states
    print("64 feasible controllers and 64 preceding-cap exclusions checked by direct sums and pivots.")


if __name__=="__main__":
    assert __debug__
    main()

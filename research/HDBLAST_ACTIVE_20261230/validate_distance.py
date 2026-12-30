"""Multistart numerical L-infinity distances. Requires NumPy and SciPy.

Use python3 -IB validate_distance.py from this study directory.
SLSQP estimates an upper value. A separate Taylor subdivision checks each
full delay square within 2e-9 of that value. Both use ordinary floating
point and the same tabulated moments. Roundoff is not enclosed.
"""
from pathlib import Path
from itertools import combinations, product
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.spatial.distance import cdist

here = Path(__file__).resolve().parent
study = here
sys.path.insert(0,str(study))
import odd
import work

vac = np.array([odd.vacuum(.15),0.,odd.vacuum(.20),0.])
omega = 1j*np.arange(-28,29,2)
delays = np.linspace(0.,.16,513)
phases = np.exp(np.outer(delays,omega))


def curves(equal):
    C = odd.curves(study/'odd_gram.csv')
    L = work.curves(study/'work_modes.csv')
    data = {'vacuum':{},'offset':{},'control':{},'centered':{}}
    def insert(tag,key,modes):
        v = (phases@modes).real if tag!='vacuum' else vac[None,:]
        data[tag][key] = (modes,v)
    insert('vacuum','vacuum',(omega==0)[:,None]*vac)
    for row in odd.read(study/'states.csv'):
        key = row['run']
        tag = key.split('_')[-1]
        modes = np.array([[table[key,T].get(w,0j) for T in (.15,.20) for table in (C,L)]
                          for w in range(-28,29,2)])
        if equal:
            p = 8./float(row['free'])
            assert 0 < p < 1
            modes *= p
            modes[omega==0] += (1-p)*vac
        insert(tag,key,modes)
    assert [len(rows) for rows in data.values()] == [1,6,6,6]
    return data


def candidate(A,B):
    a,f = A
    b,g = B
    def point(t,c):
        z = np.exp(t*omega)
        return (z@c).real,((omega*z)@c).real
    def delta(x):
        u,du = point(x[0],a)
        v,dv = point(x[1],b)
        return (u-v)/1000,np.column_stack((du,-dv))/1000
    # Epigraph form of max(abs(f_i - g_i)). The third variable is
    # the distance divided by 1,000 to balance function and delay units.
    def inequalities(x):
        r,_ = delta(x)
        return np.r_[x[2]+r,x[2]-r]
    def jacobian(x):
        _,J = delta(x)
        return np.column_stack((np.vstack((J,-J)),np.ones(8)))
    # Search every grid pair. Keep several separated seeds in delay space.
    distances = cdist(f,g,metric='chebyshev')
    best = (np.inf,0,0)
    for _ in range(4):
        i,j = np.unravel_index(distances.argmin(),distances.shape)
        x = [delays[i],delays[j],distances[i,j]/1000]
        out = minimize(lambda x:x[2],x,jac=lambda x:[0.,0.,1.],
                       constraints=dict(type='ineq',fun=inequalities,jac=jacobian),
                       bounds=[(0.,.16),(0.,.16),(0.,None)], method='SLSQP',
                       options={'ftol':2.e-14,'maxiter':100})
        for z in (x,out.x):
            t,s = np.clip(z[:2],0.,.16)
            best = min(best,(1000*np.max(abs(delta((t,s))[0])),t,s))
        distances[max(i-24,0):i+25,max(j-24,0):j+25] = np.inf
    return best


def exclude(a,b,threshold):
    """Test that no smaller distance survives on the whole square."""
    h = .08
    x = y = np.array([h])
    curvature = (abs(a)+abs(b)).T @ abs(omega)**2
    vacuum = not a[omega!=0].any()
    def evaluate(x,c):
        z = np.exp(x[:,None]*omega)
        return (z@c).real, ((z*omega)@c).real
    for _ in range(50):
        f,df = evaluate(x,a)
        g,dg = evaluate(y,b)
        # Each coordinate stays within the linear variation plus the
        # quadratic remainder at half-width h. Exclude if one is too far.
        lo = abs(f-g)-h*(abs(df)+abs(dg))-.5*h*h*curvature
        keep = lo.max(axis=1)<threshold
        if not keep.any():
            return
        h *= .5
        if vacuum:  # the first curve is constant
            x = np.repeat(x[keep],2)
            y = (y[keep,None]+h*np.array([-1,1])).ravel()
        else:
            x = (x[keep,None]+h*np.array([-1,-1,1,1])).ravel()
            y = (y[keep,None]+h*np.array([-1,1,-1,1])).ravel()
        assert len(y) < 100000
    raise ArithmeticError("Unresolved delay boxes")


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    for case in ('raw','equal8'):
        groups = curves(case=='equal8')
        for left,right in combinations(groups.values(),2):
            d,t,s,i,j = min((*candidate(left[i],right[j]),i,j) for i,j in product(left,right))
            for A,B in product(left.values(),right.values()):
                exclude(A[0],B[0],d-2.e-9)
            print(case,f'{d:.8f}',i,f'{t:.12f}',j,f'{s:.12f}',flush=True)

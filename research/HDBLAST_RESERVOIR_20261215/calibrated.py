"""Check the finite-time comparison using integer bounds and a sparse solver."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/'HDBLAST_TRANSFER_20261215'
grid = run_path(str(SOURCE/'grid_exact.py'))
kin = run_path(str(SOURCE/'kinetic.py'))
S = grid['S']
BUDGET, ALPHA, TIME = 20, 2, 300
TARGET = F(2, 25)


def rate_bounds(i, j, amp, d, weight, rule):
    """Enclose S times a directed rate out of state i."""
    gap = abs(d[i]-d[j])
    lo = F(2*amp**2, S*S+(gap+320)**2)
    hi = F(2*(amp+1)**2, S*S+max(0, gap-320)**2)
    a,b = weight[i]
    c,e = weight[j]
    if rule == 'barker':
        lo *= F(2*c, c+b)
        hi *= F(2*e, e+a)
    else:
        assert rule == 'metropolis'
        lo *= min(F(c,b), 1)
        hi *= min(F(e,a), 1)
    return int(S*lo), int(S*hi)+1


def certified(rule):
    start, count, d, obs = grid['system'](0)
    same, all_edges, d2, obs2 = grid['system'](1)
    assert (start,d,obs) == (same,d2,obs2)
    assert len(d)==331 and TIME==300 and ALPHA==2 and BUDGET==20
    assert min(BUDGET*S-x for x in d)>160
    w = [((BUDGET*S-x-160)**ALPHA,(BUDGET*S-x+160)**ALPHA) for x in d]
    conversion, scattering = [], []
    for i, row in enumerate(all_edges):
        shared = dict(count[i])
        c, s = [], []
        for j, h in row:
            if j in shared:
                assert shared.pop(j) == h
                c.append((j,*rate_bounds(i,j,h,d,w,'barker')))
            elif rule:
                s.append((j,*rate_bounds(i,j,h,d,w,rule)))
        assert not shared
        conversion.append(c)
        scattering.append(s)
    ml = mh = F(1)
    if rule:
        # Lower and upper bounds on equilibrium scattering intensity.
        u = sum(w[i][0]*lo for i,row in enumerate(scattering) for _,lo,hi in row)
        v = sum(w[i][1]*hi for i,row in enumerate(scattering) for _,lo,hi in row)
        ml = TARGET*S*sum(a for a,b in w)/v
        mh = TARGET*S*sum(b for a,b in w)/u
        assert 0 < ml <= mh < 2
        print(rule, 'scattering multiplier', float(ml), 'width', float(mh-ml))
    # Convert directed outgoing rates to a column-stochastic step.
    incoming = [[] for _ in d]
    err = 0
    for i, row in enumerate(conversion):
        edges = row + [(j,int(lo*ml),int(hi*mh)+1) for j,lo,hi in scattering[i]]
        err = max(err,2*sum(hi-lo for j,lo,hi in edges))
        assert sum(hi for j,lo,hi in edges)<4*S
        for j, lo, hi in edges:
            assert 0<lo<=hi
            incoming[j].append((i,lo))
        incoming[i].append((i,4*S-sum(lo for _,lo,_ in edges)))
    assert err <= 64000
    # The tail/error argument here is purely stochastic.
    tail = F(40**161, factorial(161))/(1-F(40,162))
    prob_err = F(TIME*err, S) + 30*(2*tail+F(331*161,S))
    assert prob_err < F('1e-15')
    assert 20*prob_err+F(320,S)<F('1e-13')
    p = [0]*len(d)
    p[start]=S
    weights = [40**j*(factorial(160)//factorial(j)) for j in range(161)]
    for _ in range(TIME//10):
        p = kin['block'](incoming,p,S,weights)
    assert 0<=S-sum(p)<=30*161*331
    labels=[obs[0],obs[6],[obs[2][start]-a for a in obs[2]],d]
    assert all(max(map(abs,v))+320<20*S for v in labels)
    return [F(sum(a*b for a,b in zip(label,p)),S*S) for label in labels]


def check_sparse(results):
    import numpy as np
    from scipy.sparse.linalg import expm_multiply
    numerical=run_path(str(HERE/'rates.py'))
    build,obs=numerical['build'],numerical['observables']
    ix,w,(c,_)=build(BUDGET,ALPHA,1,'barker')
    p=np.eye(len(w))[0]
    worst=0.
    for rule, ref in results.items():
        _,z,(_,s)=build(BUDGET,ALPHA,1,rule or 'barker')
        assert np.allclose(w,z)
        if rule:
            s=s*(float(TARGET)/(-w@s.diagonal()))
            assert abs(-w@s.diagonal()-float(TARGET))<1e-13
        gen=c+s if rule else c
        assert np.linalg.norm(gen@w,1)<1e-12
        out=expm_multiply(TIME*gen,p)
        actual=obs[:,ix]@out
        worst=max(worst,max(abs(actual-np.array(ref,float))))
    assert worst<1.e-10
    print('Largest sparse comparison error',worst)


def main():
    results={rule:certified(rule) for rule in (None,'barker','metropolis')}
    print('Changes in count, daughter energy, donor loss and reservoir draw')
    for rule in ('barker','metropolis'):
        change=[a-b for a,b in zip(results[rule],results[None])]
        n,e,loss,draw=change
        tol = 2*F('1e-13')
        assert n>F('0.08')+tol and loss>F('.25')+tol and draw<F('-.16')-tol
        assert abs(e-loss-draw)<F('1e-13')
        assert e>F('.0928')+tol if rule=='barker' else e<F('-.0383')-tol
        print(rule, *(f'{float(v):.10f}' for v in change))
    check_sparse(results)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

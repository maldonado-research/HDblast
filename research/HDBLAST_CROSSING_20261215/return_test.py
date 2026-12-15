"""Bounds and a numerical second passage for the high-transfer example."""
import math
import numpy as np

from crossings import LABELS, ROOT, compare, key, read, require
from kinetic import SEED, solve


def forecast(q, t, b):
    a, S, y = t['a_turn'],t['S_turn'],t['y_turn']
    c = 1.5*y
    T = (math.pi/2+math.asin(c))/math.sqrt(1-c*c)
    k = 2.6
    z = S*t['K']/q['U_star']
    tail = math.pi*k*k
    cap = t['rho_f']*k/(a*z)+SEED*q['U_star']**2/a**4*(1+tail)*math.exp(-tail)
    rmax = math.exp(y*T)*cap/S**2
    minimum = SEED - 2*rmax - math.sqrt(3*SEED*rmax)
    limit = (T+math.pi/2)/b['duration_min']
    require(minimum > .004991 >  .004928 > limit, 'second passage test')
    # Stronger comparison if decay continues. Apply damping only below cut.
    kc = 3.
    L = S*S+t['rho_f']
    optical = t['lam']*t['K']*((t['K']/q['U_star'])*(math.sqrt(L)-math.sqrt(t['rho_f']))
                               - math.pi*kc/(2*a))
    tail = math.pi*kc*kc
    surviving = t['rho_f']*kc/(a*z)*math.exp(-optical)
    surviving += SEED*q['U_star']**2/a**4*(1+tail)*math.exp(-tail)
    decay_cap = math.exp(y*T)*surviving/S**2
    require(optical > 12.49 and decay_cap < 8.1e-12, 'late decay')
    return dict(inward_max=T, r_max=rmax, optical_min=optical, r_decay_max=decay_cap,
                guaranteed_min=minimum,
                repeat_threshold=limit)


def main(write):
    stars = {key(r):r for r in read(ROOT/'crossings.csv')}
    def select(fname):
        return {key(r):r for r in read(ROOT/fname)
                if r['drag']==.3 and r['N']==1 and r['lam']==.0001}
    turns, bounds = select('turns.csv'), select('later.csv')
    jobs = [(stars[k],1,.0001,0) for k in turns]
    require(len(jobs)==40 and turns.keys()==bounds.keys(), 'return cases')
    coarse, _ = solve(jobs,.00125,64,5.,True)
    fine, error = solve(jobs,.000625,96,5.5,True)
    gap = np.max(abs(coarse/fine-1),axis=0)
    print('Return grid:',gap,'stress:',error)
    require(np.max(gap)<1e-5 and error<1e-8, 'return grid')
    rows = []
    for (q,n,lam,_),vals in zip(jobs,fine,strict=True):
        t = turns[key(q)]
        limits = forecast(q,t,bounds[key(q)])
        s,a,u,v,r,mean,amp = map(float,vals)
        require(0 < s-t['sigma_turn'] <= limits['inward_max'], 'time')
        require(0 < r < limits['r_decay_max'] < limits['r_max'] and mean-amp >= limits['guaranteed_min']
                and mean+amp < 1 and v >= t['V_turn'], 'budget')
        rows.append(dict({k:q[k] for k in LABELS}, N=n, lam=lam, sigma_return=s,
                         a_return=a,U_return=u,V_return=v,r=r,
                         no_interference=mean,phase_span=amp,minimum=mean-amp,
                         maximum=mean+amp,**limits))
    compare(ROOT/'return.csv',rows,write,1e-7)
    for k in list(rows[0])[6:]:
        print(k,min(r[k] for r in rows),max(r[k] for r in rows))

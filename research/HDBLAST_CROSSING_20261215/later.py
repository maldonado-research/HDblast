"""Minimum duration and necessary retention of the remaining energy after the turn."""
import math
from crossings import LABELS, NU, ROOT, MPL, compare, key, read, require


def wait(x, a, b):
    # Integrate u / sqrt(a*u + b) du from 1 to x. Avoid cancellation.
    r = math.sqrt(a+b)
    d = a*(x-1)/(math.sqrt(a*x+b)+r)
    return 2*d/a*(1+(r*d+d*d/3)/a)


def later(row, star):
    w = star['hidden']
    x, y, V = row['a_turn'], row['y_turn'], row['V_turn']
    L = row['S_turn']**2 + row['rho_f']
    B = (w+V)/x**4
    require(math.isclose(L+B, y*y, rel_tol=1e-10) and 0 < y < 2/3, 'turn')
    A = L/(1-1.5*y)
    need = (NU*w/.1 - V)/x**4
    X = max(1.,need/A)
    duration = wait(X,A,B)
    ceiling = min(1., 2*math.pi/duration) if duration else 1.
    require(math.isclose((X**1.5-1)*2/3/math.sqrt(A),wait(X,A,0),rel_tol=1e-10),
            'matter limit')
    require(NU*w/(V+x**4*A*X) <= .1+1.e-12, 'target')
    return dict({k:row[k] for k in (*LABELS,'N','lam')}, remaining=L,
                radiation=B, envelope=A, expansion_min=X, duration_min=duration,
                sigma_min=star['sigma_star']+row['sigma_turn']+duration,
                periodic_loss_ceiling=ceiling)


def main(write):
    stars = {key(r):r for r in read(ROOT/'crossings.csv')}
    turns = read(ROOT/'turns.csv') + read(ROOT/'species.csv')
    data = [later(r,stars[key(r)]) for r in turns]
    require(len(data) == len({(*key(r),r['N'],r['lam']) for r in data}) == 1080,
            'unique results')
    prior = {key(r):r for r in read(ROOT/'radiative.csv')}
    for d,t in zip(data,turns,strict=True):
        q = prior[key(t)]
        h = math.sqrt(8*math.pi*.01/t['N'])
        g = h*q['phi_exit_GeV']/q['M5_GeV']
        j = h*math.sqrt(6)*MPL*t['S_turn']/q['M5_GeV']
        threshold = t['N']*g*g
        require((t['N']==160) == (g < 1) and j <= g,'mass ordering')
        require(math.isclose(threshold,.02*8*math.pi*.01*q['phi_exit_GeV']**2*
                q['M5_GeV']/(MPL**2*q['mass_GeV']),rel_tol=1e-11),'M5')
        d.update(exit_mass_ratio=g,turn_mass_ratio=j,
                 min_species=math.floor(threshold)+1,
                 loop_residual_04=q['residual_04']*30/t['N'])
    strong = [r for r in data if r['drag']==.3 and r['N']==1 and r['lam']==.0001]
    require(len(strong)==40 and min(r['duration_min'] for r in strong)>200*math.pi,
            'one percent comparison')
    compare(ROOT/'later.csv',data,write,1e-8)


if __name__ == '__main__':
    import sys
    main('--write' in sys.argv)

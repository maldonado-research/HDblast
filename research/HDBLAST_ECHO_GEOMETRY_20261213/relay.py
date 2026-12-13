"""Direct and five-subarc Vaidya-AdS ray shooting on reduced shell backgrounds."""
import argparse
from bisect import bisect_left
import csv
from functools import lru_cache
from hashlib import sha256
from math import exp
from pathlib import Path
from runpy import run_path

import numpy as np

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')

HERE = Path(__file__).resolve().parent
source = HERE/'rays.py'
assert sha256(source.read_bytes()).hexdigest() == 'd83b325b4421ff3c7acc8379d562544236a92458e514c4c58f6b2e02628acaa0'
rays = run_path(str(source))
m = rays['MASS']


def background(line, case, R, fine):
    """Keep each dense solution separate across the echoes and cutoff copies."""
    pre, drive = line.pulse(case, fine)
    cut = pre[7,-1]
    y = pre[:,-1].copy()
    y[7] = 0.
    grids = (pre[7], np.linspace(cut,.05,2001 if fine else 1001),
             np.linspace(.05,2.,4001 if fine else 2001))
    steps = (cut/192, .0002, .02)
    previous = [None]*3
    ends, pieces = [], []
    for k in range(3):
        current = []
        for i, (nodes, step, old) in enumerate(zip(grids,steps,previous)):
            if k == i == 0:
                current.append(line.record(nodes,pre,m,drive,None,0)[0])
                continue
            end = .21 if (k,i)==(2,2) else nodes[-1]
            sol = line.interval(y,m,old,R if k else 0,nodes[0],end,step,fine)
            assert not sol.status
            y = sol.y[:,-1]
            ends.append(2*k+end)
            pieces.append((2*k,sol.sol))
            if k < 2:
                current.append(line.record(nodes,sol.sol(nodes),m,0,old,R if k else 0)[0])
        previous = current

    @lru_cache(maxsize=32768)
    def state(s):
        assert 1.49 < s < 4.21
        base, interp = pieces[bisect_left(ends,s)]
        n,H,phi,u,rho,mass,E,t,_ = interp(s-base)
        a = line.a0*exp(n)
        e = line.potential(phi,m)[0]+.5*u*u+rho
        B = 1+e-H
        M = a**4*(H*H+a**-2-e*(2+e))
        assert abs(M-mass) < 1e-8 and abs(e-E) < 1e-11
        assert H < 0 and B > 0 and a > 4.5 and M > 0 and rho > 0
        k = 3*u*u+4*rho
        dB = a*(B*k-a**-2+2*mass/a**4)
        return a,B,M,dB,t,k

    return state,cut


def replay_echo(bg,cut,s0,s1,sample):
    """Replay a solved launch with fixed steps that explicitly resolve the second echo."""
    ell = sample['shell_angle']
    def rate(s, y):
        a,B,M,dB,_,_ = bg(s)
        U = 1/a
        X,Y,_ = y
        w = U+ell**2*X
        J = .5*(w+U)*(1-M*(w*w+U*U))
        return np.array([Y+ell*(.5*Y*Y-J*X)/B, -(w-2*M*w**3)*(1+ell*Y/B)-dB,
                         ((J+dB)*X-.5*Y**2)/B**2])/(s1-s0)

    y = np.array([0.,(sample['launch']-bg(s0)[1])/ell,0.])
    nodes = sorted({s0,4.,4.+cut,4.05,s1})
    for a,b in zip(nodes,nodes[1:]):
        h = (b-a)/128
        for i in range(128):
            s = a+i*h
            d = rate(s,y)
            e = rate(s+h/2,y+h*d/2)
            f = rate(s+h/2,y+h*e/2)
            g = rate(s+h,y+h*f)
            y += h*(d+2*e+2*f+g)/6
    return abs(y[0]),abs(y[2]*ell**3/sample['gain']-1)


def measure(line, case, R, fine):
    bg,cut = background(line,case,R,fine)
    residuals = np.zeros(7)
    row = dict(case=case,R=R)
    for name, start in [('early',15),('late',37)]:
        def arc(j, width):
            # The original solver takes a clock relative to its fixed center.
            mid = (2*j+width)/20
            def shifted(s):
                return bg(mid+(s-rays['CENTER']))
            sample, err = rays['shoot_pair'](shifted,line.a0,width/10,fine)
            np.maximum(residuals[:5],err,out=residuals[:5])
            if fine and j <= 40 < j+width:
                repeat = replay_echo(bg,cut,j/10,(j+width)/10,sample)
                np.maximum(residuals[5:],repeat,out=residuals[5:])
            return 1e9*sample['gain']

        direct = arc(start,5)
        parts = [arc(start+i,1) for i in range(5)]
        row[name+'_gain'] = direct
        for j, part in enumerate(parts,1):
            row[name+'_arc'+str(j)] = part
        row[name+'_via'] = sum(parts)
        row[name+'_gap'] = direct-sum(parts)
    row['change'] = row['late_gap']-row['early_gap']
    return row,residuals


def checks(rows, directory):
    with (directory/'reach.csv').open() as f:
        reach = {(float(r['s0']),float(r['s1']),r['channel']):r for r in csv.DictReader(f)}
    with (directory/'change.csv').open() as f:
        change = {r['channel']:r for r in csv.DictReader(f)}
    margins = []

    def check(bound,key,val):
        lo,hi = [float(bound[key+'_'+tag+'_nrad']) for tag in ('min','max')]
        margins.append(min(val-lo,hi-val))
        assert lo < val < hi, (bound,key,val)

    for row in rows:
        sign = 'negative' if row['R']<0 else 'positive'
        for name, start in [('early',15),('late',37)]:
            for key in ('gain','via','gap'):
                check(reach[start/10,(start+5)/10,sign],key,row[name+'_'+key])
            for j in range(5):
                check(reach[(start+j)/10,(start+j+1)/10,sign],'gain',row[name+'_arc'+str(j+1)])
        check(change[sign],'change',row['change'])
    print('Comparisons inside the tabulated ranges and minimum margin in nrad',len(margins),min(margins))


def difference(a,b):
    return max(abs(a[k]/b[k]-1) for k in a if k not in ('case','R'))


def run(line):
    solver = 0.
    residuals = np.zeros(7)
    rows = []
    for case in sorted(line.inputs):
        for R in (-.3,.3):
            low,c = measure(line,case,R,False)
            high,f = measure(line,case,R,True)
            residuals = np.maximum(residuals,np.maximum(c,f))
            solver = max(solver,difference(low,high))
            print(case,R,high['early_gap'],high['late_gap'],high['change'],flush=True)
            rows.append(high)
        assert rows[-1]['early_gap']==rows[-2]['early_gap']
    assert len(rows)==8
    records = {(r['case'],r['R']):r for r in rows}
    grid = max(difference(r,records[(r['case'][0]+'-8192',r['R'])])
               for r in rows if r['case'].endswith('16384'))
    print('Endpoint and launch errors, relative gain checks',residuals[:5])
    print('Echo replay endpoint and relative gain error',residuals[5:])
    print('Largest relative changes under solver and input refinement',solver,grid)
    assert solver < 1e-6 and grid < .001
    assert np.all(residuals < [1e-11,1e-12,1e-10,2e-6,.001,1e-9,1e-7])
    return rows


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--research', type=Path, default=HERE.parent)
    cli.add_argument('--bounds', type=Path, default=HERE)
    cli.add_argument('--write', type=Path)
    args = cli.parse_args()
    rows = run(rays['load'](args.research))
    checks(rows,args.bounds)
    if args.write:
        with args.write.open('w',newline='') as f:
            writer = csv.DictWriter(f,list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    rays['validate'](rows,args.write or HERE/'relay.csv')
    print('Checked 96 ray pairs at both solver settings.')

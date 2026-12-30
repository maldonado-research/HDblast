"""Independent pilot half-load test with only positive Strang steps."""
import csv
from math import isclose
import os
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
table = here/'positive.csv'
cases = ('disabled','centered','offset')
steps = (.00075, .000375)
width = .145
coeff = 2.5
kappa = 4*coeff/3
dims = (63,8,6,6,6)


def test(folder, case, h):
    import numpy as np
    from scipy.linalg import eigh_tridiagonal
    name = 'pilot_'+case
    with (folder/(name+'_wall.csv')).open() as f:
        wall = next(csv.DictReader(f))
    with np.load(folder/(name+'.npz')) as f:
        psi = f['u'].reshape(dims).astype(complex)
        ground = float(f['G'])
        cached = f['V'].reshape(dims)
    initial = float(wall['D'])/2
    p = kappa*float(wall['speed'])**3
    assert abs(initial-coeff*(p/kappa)**(4/3)) < 1e-9
    # Build each free block in quadrature coordinates.
    i = np.arange(1,64)
    y2 = ((i/32-1)*4.5)**2
    sine = np.sin(np.pi*np.outer(i,i)/64)/np.sqrt(32)
    blocks = [(sine,(np.pi*i/9)**2/2)]
    q = np.zeros(dims[1:])
    offset = np.zeros_like(q)
    nsq = np.arange(1,5)**2
    for axis, deg in enumerate(nsq):
        j = np.arange(dims[axis+1])
        f = np.sqrt((axis+1)*np.sqrt(deg+900))
        diag = 2*j+deg/2
        nodes,basis = eigh_tridiagonal(diag/f,np.sqrt(j[1:]*(j[:-1]+deg/2))/f)
        shape = [1]*4
        shape[axis] = -1
        q += nodes.reshape(shape)
        offset += (deg-f*f)*nodes.reshape(shape)/2
        blocks.append((basis,f*diag))
    # Eigenvector signs determine the file basis. Check against initial H and V.
    kinetic = [(b.T*e)@b for b,e in blocks]
    evolution = [(b.T*np.exp(-1j*h*e))@b for b,e in blocks]
    position = (y2[:,None]*q.reshape(1,-1)).reshape(dims)
    base = (y2.reshape(-1,1,1,1,1)-1)/2 + offset

    def transform(a,m,axis):
        b = np.moveaxis(a,axis,0)
        return np.moveaxis((m@b.reshape(len(m),-1)).reshape(b.shape),0,axis)

    def effects(s, a):
        x = min(1., s/width)
        g = 10*(1-x)**3*(1+3*x+6*x*x)
        dg = -300*x*x*(1-x)**2/width
        omega = np.sqrt(nsq+g*g*y2[:,None])
        shift = ((omega@nsq)/2+ground*g/10).reshape(-1,1,1,1,1)
        potential = base+(g*g/2)*position-shift
        prob = abs(a)**2
        radial = np.sum(position*prob)
        pump = prob.reshape(63,-1).sum(axis=1)
        slope = g*(radial-(y2*pump)@((1/omega)@nsq)/2)-ground/10
        return potential, -dg*slope

    def energy(a,potential,clock):
        free = sum(np.vdot(a,transform(a,m,k)).real for k,m in enumerate(kinetic))
        return free+np.sum(abs(a)**2*potential)+coeff*(clock/kappa)**(4/3)

    s = 0.
    V,force = effects(s,psi)
    assert np.max(abs(V+ground-cached)) < 1e-9
    total = initial+float(wall['H'])
    assert abs(energy(psi,V,p)-total)<1e-8
    # p is staggered by a half step. Merge adjacent half kicks at interior nodes.
    p += h*force/2
    assert p>0
    maxerr = 0.
    psi *= np.exp(-.5j*h*V)
    for n in range(1, int(.13/h)+1):
        speed = (p/kappa)**(1/3)
        s += h*speed
        for k,m in enumerate(evolution):
            psi = transform(psi,m,k)
        V,force = effects(s,psi)
        trial = p+h*force
        if trial <= 0:
            status = 'boundary'
            time = (n-.5+p/(p-trial))*h
            progress = s/width
            break
        synced = (p+trial)/2
        state = psi*np.exp(-.5j*h*V)
        maxerr = max(maxerr,abs(energy(state,V,synced)-total))
        if s>=width:
            status = 'complete'
            time = n*h-(s-width)/speed
            progress = 1.
            break
        p = trial
        psi = state*np.exp(-.5j*h*V)
    else:
        raise ArithmeticError('No event by the stop time')
    assert time+float(wall['eta']) < float(wall['etaMax'])
    return dict(run=name,step=h,status=status,node=n,time=time,progress=progress,
                s_node=s,force=force,p_before=p,p_trial=trial,energy_before=coeff*(p/kappa)**(4/3),
                norm_error=abs(np.vdot(psi,psi).real-1.),max_error=maxerr)


def check(rows):
    assert [(r['run'],float(r['step'])) for r in rows] == [('pilot_'+c,h) for c in cases for h in steps]
    for r in rows:
        h,t,x,s,p,q,F,D = (float(r[k]) for k in
            ('step','time','progress','s_node','p_before','p_trial','force','energy_before'))
        n = int(r['node'])
        assert n>0 and p>0 and F<=0 and s>0
        assert isclose(q,p+h*F,abs_tol=1e-12)
        assert isclose(D,coeff*(p/kappa)**(4/3),abs_tol=1e-12)
        if r['run']=='pilot_centered':
            assert r['status']=='complete' and s>=width and x==1 and q==p and 4.93<D<4.94
            assert (n-1)*h < t <= n*h and .10185<t<.10186
            assert isclose(t,n*h-(s-width)/(p/kappa)**(1/3),abs_tol=1e-13)
        else:
            assert r['status']=='boundary' and q<0 and .57<x<.61
            assert isclose(x,s/width,abs_tol=1e-13)
            assert isclose(t,(n-.5+p/(p-q))*h,abs_tol=1e-13)
            assert (n-.5)*h<t<(n+.5)*h
            if r['run']=='pilot_disabled':
                assert .06103<t<.06104
            else:
                assert .05812<t<.05813
        assert 0<=float(r['norm_error'])<1e-10 and 0<=float(r['max_error'])<.0028
    for a,b in zip(rows[::2],rows[1::2]):
        assert abs(float(a['time'])-float(b['time'])) < 6e-7
        assert abs(float(a['progress'])-float(b['progress'])) < .0008
        assert float(b['max_error']) < float(a['max_error'])


def main():
    if not __debug__ or len(sys.argv)>2:
        raise SystemExit('python3 -B positive.py [CACHE]')
    if len(sys.argv)>1:
        for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
            os.environ[key]='1'
        rows = []
        for c in cases:
            for h in steps:
                r = test(Path(sys.argv[1]),c,h)
                print(r['run'],h,r['status'],r['time'],r['progress'],flush=True)
                rows.append(r)
        check(rows)
        with table.open('w',newline='') as dst:
            w=csv.DictWriter(dst,fieldnames=list(rows[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with table.open() as src:
        check(list(csv.DictReader(src)))
    print('Verified all six positive-step Strang tests.')


if __name__=='__main__':
    main()

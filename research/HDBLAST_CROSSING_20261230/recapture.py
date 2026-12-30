"""Sufficient redshift and charge tests for repeated receiver hits."""
from pathlib import Path
from math import expm1, log, sqrt
import csv
import sys

ROOT = Path(__file__).resolve().parent
PREV = ROOT.parent / 'HDBLAST_BACKSCATTER_20261230'
HEADER = 'run max_abs_y min_source_mass min_k max_k max_decline'.split()


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def velocity_bounds(tk):
    return [min(k for t,k in tk), max(k for t,k in tk),
            max((k-l)/(s-t) for (t,k),(s,l) in zip(tk,tk[1:]))]


def full(raw, wave):
    data = rows(raw / (wave['run'] + '.csv'))
    assert len(data) == int(wave['nodes'])
    tk = []
    max_y, min_mass = 0., float('inf')
    for d in data:
        s,y,b,t,k = (float(d[f]) for f in ('s0','y','b','tau','k'))
        tk.append((t,k))
        max_y = max(max_y,abs(y))
        min_mass = min(min_mass,s*s*(1+s*s+y*y-b*b))
    assert all(t<s for (t,k),(s,l) in zip(tk,tk[1:]))
    return [max_y,min_mass,*velocity_bounds(tk)]


def momentum_check():
    # Differentiate p^r/ell from the original (u,r) momenta, keeping
    # the fixed-radius mass derivative separate from radial advection.
    r,m,a,aR,L = 2.4,6.,.68,.74,.3
    h = 1+r*r-m/r**2
    for streams in [[],[(.8,0.)],[(.6,.2),(.23,1.9),(.14,4.)]]:
        B = sum(b for b,x in streams)
        ar = 2*a*B/r**2
        mr = 2*sum(b*(h+(r*x)**2) for b,x in streams)
        mu = -4*L/a + a*sum(b*(h**2-(r*x)**4) for b,x in streams)
        hr = 2*r+2*m/r**3-mr/r**2
        for lam in [.1,.2,1.,1.9,3.]:
            p = 1/(r*r*lam)   # ell = 1
            q = (lam*r)**2
            dr = a*(q-h)/2
            dp = p*(a*hr + ar*(h+q)-2*a*q/r)/2
            dq = -2*q*(dp/p+dr/r)
            dh = hr*dr-mu/r**2
            lhs = (dp*(q-h)+p*(dq-dh))/(2*aR)
            var = sum(b*(x*x-lam*lam)**2 for b,x in streams)
            rhs = (a/aR)*(1/r-2*m/r**3)*lam
            rhs -= ((a/aR)*var+4*L/(a*aR*r**4))/(2*lam)
            assert abs(lhs-rhs)<1e-11


def barrier():
    k0,k1,sigma,T,m = .47,.72,9/8,1.88,2.
    source_floor = 8 - 4*.54*(sqrt(5.01)+.1)
    assert 1.8+.1*.516 < 2 and source_floor > m
    g = (2/(3*sqrt(6*m))) / (2*(sigma+k0))
    M = 1+1/(4*m)
    h = (k1+sqrt(M)/2)*expm1(2*g*T)/T
    assert h < .17
    rate = k0 - (1+.17)*(k1-k0+.17*T)/(2*sigma**2)
    assert rate > .20
    print('source floor, growth slope, decay rate', source_floor,h,rate)


def check_record(wave, values, target, budget, charge):
    y,m,lo,hi,drop = values
    assert y<.1 and m>2 and .47<lo<=hi<.72 and drop<1
    assert len(target)==len(budget)==517
    tr = [(float(d['tau']),log(float(d['R']))) for d in target]
    assert tr[0]==(0,log(2)) and tr[-1][0]<1.88
    assert abs(tr[-1][0]-float(wave['tau']))<1e-11
    assert all(t<s and a<b for (t,a),(s,b) in zip(tr,tr[1:]))
    tk = [((s+t)/2,(b-a)/(s-t)) for (t,a),(s,b) in zip(tr,tr[1:])]
    other = velocity_bounds(tk)
    assert all(abs(x-z)<eps for x,z,eps in zip(values[2:],other,[2e-6,.002,.01]))
    # Charge test on reduced records, independent of the saved full integrals.
    t = [float(d['u']) for d in budget]
    assert max(abs(x-float(d['u'])) for x,d in zip(t,target))<1e-12
    assert t[0]==0 and t[-1]==.516
    c = min(float(d['C']) for d in budget)
    assert c>0
    F = J = 0.
    first = 24*float(wave['wallQ'])
    for i,d in enumerate(budget):
        L,Q,C,P = (float(d[f]) for f in ('L','Q','C','pressure'))
        dt = (t[min(len(t)-1,i+1)]-t[max(0,i-1)])/2
        assert min(L,Q,P)>=0 and dt>0
        F += dt*L
        J += dt*P
        first += dt*max(0,L/C-24*Q)
    for x,key in [(F,'fresh'),(J,'impulse')]:
        v = float(wave[key])
        assert abs(x-v)<1e-5 and x<.54 and v<.54
    ratio = (first+(J-F)/c)*2/float(wave['energy'])
    ref = float(charge['ratio'])
    assert J>F and abs(ratio-ref)<.0002 and max(ratio,ref)<.952
    print(wave['run'], 'reduced and full ratios', round(ratio,8),round(ref,8))


def main():
    if not __debug__ or len(sys.argv) not in (1,3):
        raise SystemExit('python3 -IB recapture.py [RAW_DIRECTORY OUTPUT_DIRECTORY]')
    momentum_check()
    barrier()
    target = rows(PREV/'targets.csv')
    budget = rows(PREV/'budgets.csv')
    charges = {d['run']:d for d in rows(PREV/'charge.csv')}
    if len(sys.argv)==1:
        saved = {d['run']:d for d in rows(ROOT/'recapture.csv')}
    out = []
    for wave in rows(ROOT/'waves.csv'):
        name = wave['run']
        values = ([float(saved[name][k]) for k in HEADER[1:]] if len(sys.argv)==1
                  else full(Path(sys.argv[1]),wave))
        check_record(wave, values, [d for d in target if d['run']==name],
                     [d for d in budget if d['run']==name], charges[name])
        out.append([name,*values])
    assert len(out)==len(charges)==9
    if len(sys.argv)==3:
        with (Path(sys.argv[2])/'recapture.csv').open('w',newline='') as f:
            writer = csv.writer(f,lineterminator='\n')
            writer.writerow(HEADER)
            writer.writerows(out)


if __name__=='__main__':
    main()

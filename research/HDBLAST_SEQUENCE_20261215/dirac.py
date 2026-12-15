"""Stable Dirac probes through repeated zeros of a free expanding scalar."""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from scipy.integrate import simpson, solve_ivp

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / 'HDBLAST_CROSSING_20261215' / 'crossings.csv'
G, N, MPL = 5.1e-7, 160, 2.435e18
TURNS = 64
K_MAX = 8


def check(ok, label):
    if not ok:
        raise ValueError(label)


def histories():
    with INPUT.open(newline='') as f:
        rows = [r for r in csv.DictReader(f) if float(r['drag']) == .30]
    check(len(rows) == 40, 'strong histories')
    rows.sort(key=lambda r: float(r['U_star']))
    return [rows[0], rows[-1]]


class Free:
    def __init__(self, row, tolerance=2.e-13):
        self.row = row
        self.speed = float(row['U_star'])
        self.w = float(row['hidden'])
        h = math.sqrt(8*math.pi*G/N)
        self.mu = h * math.sqrt(6) * MPL / float(row['mass_GeV'])
        self.K = math.sqrt(self.mu * self.speed)
        self.begin = -12/self.K
        check(self.begin > -float(row['sigma_star']), 'initial time')

        def rhs(t, z):
            s, u, a = z
            y = math.sqrt(s*s + u*u + self.w/a**4)
            return u, -s-3*y*u, a*y

        def evolve(t):
            sol = solve_ivp(rhs, (0, t), [0, self.speed, 1], method='DOP853',
                            rtol=tolerance, atol=.002*tolerance, max_step=.12,
                            events=(lambda t,z:z[0],lambda t,z:z[1]), dense_output=True)
            check(sol.success, sol.message)
            return sol

        past, future = evolve(self.begin), evolve(math.pi*(TURNS+1))
        self.past, self.future = past.sol, future.sol
        self.zeros, turns = [t[:TURNS] for t in future.t_events]
        edges = np.r_[self.begin, turns]
        check(len(turns) == len(self.zeros) == TURNS and
              np.all((edges[:-1] < self.zeros) & (self.zeros < turns)), 'crossings')
        self.edges = edges
        _, speed, scale = self.future(self.zeros)
        self.Kj = np.sqrt(self.mu * abs(speed))
        self.width = self.Kj*scale/self.K
        self.turn_states = self.future(turns)
        check(np.max(abs(self.turn_states[1])) < 1.e-12, 'turn residual')

    def __call__(self, t):
        if np.isscalar(t):
            return (self.past if t<0 else self.future)(t)
        i = np.searchsorted(t,0)
        return (self.future(t) if i==0 else
                np.hstack((self.past(t[:i]), self.future(t[i:]))))


def rotate_y(angle):
    c, s = np.cos(angle/2), np.sin(angle/2)
    return np.stack([c,-s,s,c],axis=-1).reshape(-1,2,2)


def bases(bg, t, k):
    S,U,a = bg(t)
    rad = bg.w/a**4
    y = math.sqrt(S*S+U*U+rad)
    mass, md = bg.mu*S, bg.mu*U
    mdd = -mass-3*y*md
    p = k*bg.K/a
    pd = -y*p
    pdd = (y*y+3*U*U+2*rad)*p
    w = np.hypot(mass,p)
    wd = (mass*md+p*pd)/w
    td = (mass*pd-p*md)/w**2
    tdd = (mass*pdd-p*mdd)/w**2 - 2*wd/w*td
    phi = np.arctan2(td,2*w)
    fd = 2*(w*tdd-wd*td)/(4*w*w+td*td)
    xi = np.arctan2(-fd,np.hypot(2*w,td))
    b0 = rotate_y(np.arctan2(p,mass))
    c, s = np.cos(phi/2), -1j*np.sin(phi/2)
    b1 = b0 @ np.stack([c,s,s,c],axis=-1).reshape(-1,2,2)
    return np.stack([b0,b1,b1@rotate_y(xi)])


def transfer(bg, left, right, k, phase):
    # Use the monotonicity of S^2+U^2 and of 1/a to limit the phase per step.
    S,U,a = bg(left)
    bound = math.hypot(bg.mu*math.hypot(S,U), K_MAX*bg.K/a)
    count = math.ceil((right-left)*bound/phase)
    dt = (right-left)/count
    g = math.sqrt(3)/6
    t = left+dt*(np.arange(count)[:,None]+np.array([.5-g,.5+g]))
    S,_,a = bg(t.ravel())
    W = dt*np.array([[.25+g,.25-g],[.25-g,.25+g]])
    z = (bg.mu*S.reshape(-1,2)@W).ravel()
    q = ((bg.K/a).reshape(-1,2)@W).ravel()
    u,v = np.ones(len(k),complex),np.zeros(len(k),complex)
    for m,f in zip(z,q):
        p = f*k
        w = np.sqrt(m*m+p*p)
        r = -1j*np.sin(w)/w
        d,b = np.cos(w)+r*m,r*p
        u,v = d*u+b*v,b*u+d.conj()*v
    check(np.max(abs(abs(u)**2+abs(v)**2-1))<1e-11,'arc norm')
    return np.stack([u,-v.conj(),v,u.conj()],axis=-1).reshape(-1,2,2)


def propagate(bg,k,phase):
    start = bases(bg,bg.begin,k)[2]
    state = start[:,:,1]
    avg = np.zeros(len(k))
    gauss = np.zeros(len(k))
    for j,(left,right) in enumerate(zip(bg.edges[:-1],bg.edges[1:])):
        tr = transfer(bg,left,right,k,phase)
        end = bases(bg,right,k)
        state = (tr@state[...,None])[...,0]
        check(np.max(abs((abs(state)**2).sum(axis=1)-1))<1.e-10,'cumulative norm')
        coh = abs(np.sum(end[:,:,:,0].conj()*state,axis=2))**2
        flip = abs(np.sum(end[2,:,:,0].conj()*(tr@start)[:,:,1],axis=1))**2
        pg = np.exp(-math.pi*(k/bg.width[j])**2)
        avg = avg + flip*(1-2*avg)
        gauss = gauss + pg*(1-2*gauss)
        start = end[2]
        yield np.vstack([coh, avg, gauss, flip, pg])


def moment(k,n):
    return 4*math.pi*simpson(k*k*n,x=k)

def direct(bg,k):
    # Independent integration of modes and background in polar scalar variables.
    # Run directly from the initial surface without resetting or SU(2) compression.
    S,U,a = bg(bg.begin)
    init = np.r_[math.atan2(S,U), math.hypot(S,U), a,
                 bases(bg,bg.begin,k)[2,:,:,1].T.ravel()]

    def rhs(_,state):
        theta,R,a = state[:3].real
        u,v = state[3:].reshape(2,-1)
        y = math.sqrt(R*R + bg.w/a**4)
        c,s = math.cos(theta),math.sin(theta)
        m,p = bg.mu*R*s, k*bg.K/a
        out = np.empty_like(state)
        out[:3] = 1+3*y*s*c,-3*y*R*c*c,y*a
        out[3:] = -1j*np.r_[m*u+p*v,p*u-m*v]
        return out

    sol = solve_ivp(rhs,(bg.begin,bg.edges[-1]),init,t_eval=bg.edges[1:],
                    method='DOP853',rtol=2.e-11,atol=1.e-13)
    check(sol.success, sol.message)
    theta,R,a = sol.y[:3].real
    check(np.max(abs(np.cos(theta)))<1.e-8, 'independent arc angles')
    check(np.max(abs(a/bg.turn_states[2]-1))<1.e-8, 'independent expansion')
    positive = np.stack([bases(bg,t,k)[2,:,:,0] for t in sol.t])
    state = sol.y[3:].T.reshape(-1,2,len(k)).transpose(0,2,1)
    return abs((positive.conj()*state).sum(axis=2))**2

def positive_moments(k, occupation, width, factor):
    # Interpolate signed changes BEFORE clipping. The occupation is even in
    # momentum. Reflect about both edges, then use periodic Fourier interpolation.
    from scipy.signal import resample
    delta = np.diff(occupation,axis=0,prepend=0.)
    count = (len(k)-1)*factor
    q = np.linspace(0,k[-1],count+1)
    result = np.empty((TURNS,2))
    for begin in range(0,TURNS,8):
        ix = slice(begin, begin+8)
        d = delta[ix]
        reflected = np.concatenate((d,d[:,-2:0:-1]),axis=1)
        signed = resample(reflected,2*count,axis=1)[:,:count+1]
        positive = np.maximum(signed,0.)
        for col,l in enumerate((2,4)):
            ref = .5*(2/math.pi)**((l+1)/2)*math.gamma((l+1)/2)
            result[ix,col] = simpson(q**l*positive,x=q)/(ref*width[ix]**(l+1))
    return result


def evaluate(row):
    bg = Free(row)
    k = np.linspace(0,K_MAX,K_MAX*512+1)
    full = np.stack(list(propagate(bg,k,.3)))
    check(np.min(full)>-1.e-10 and np.max(full)<1+1.e-10,'occupation')
    check(np.max(abs(full[:,:5,0]-(np.arange(TURNS)%2==0)[:,None]))<1.e-10,
          'zero mode parity')
    fine = np.stack(list(propagate(Free(row,5.e-14),k[::8],.15)))
    step = np.max(abs(full[...,::8]-fine))
    check(step<1.e-6,'step convergence')
    idx = np.arange(256,2049,256)
    diff = np.max(abs(direct(bg,k[idx])-full[:,2][:,idx]))
    check(diff<1.e-6, 'polar DOP853 comparison')

    spectra = full[:,:5]
    numbers = moment(k,spectra)
    momenta = math.pi/2*moment(k,k*spectra)
    peaks = k[np.argmax(spectra[:,2:5]*k**2,axis=2)]
    # Check the principal B2 spectra (coherent, dephased and Gaussian).
    primary = spectra[:,2:5]
    def change(ix):
        return max(np.max(abs(current[:,2:5]-moment(k[ix],(weights*primary)[...,ix])))
                   for weights,current in [(1,numbers),(k*math.pi/2,momenta)])
    quad,cut = change(slice(None,None,2)),change(slice(0,6*512+1))
    check(quad<1.e-8 and cut<1.e-5, 'momentum refinement')

    occupation = spectra[:,2]
    I = positive_moments(k,occupation,bg.width,16)
    def icheck(ix,factor):
        return np.max(abs(I-positive_moments(k[ix],occupation[:,ix],bg.width,factor)))
    spacing = icheck(slice(None,None,2),32)
    clip = icheck(slice(None),8)
    edge = icheck(slice(0,6*512+1),16)
    check(spacing<1.e-9 and clip<5.e-6 and edge<1.e-8, 'positive moments')
    check(np.max(I[:,0]) < .356 and np.max(I[:,1]) < .238,'moment comparison')
    delta = np.diff(occupation,axis=0,prepend=0.)
    check(np.max(abs(delta)-np.sqrt(full[:,5]))<1.e-10, 'projector inequality')
    check(np.max(abs(delta[0]-full[0,5]))<1.e-10,'initial vacuum')
    # Locate the largest positive excess over the Gaussian sqrt(P) comparison.
    excess = delta - np.sqrt(full[:,6])
    i = np.unravel_index(np.argmax(excess),excess.shape)[1]

    S,U,a = bg.turn_states
    energy = np.hypot((bg.mu/bg.K*S)[:,None],k/a[:,None])
    ratio = 8*G/math.pi**2*bg.speed**2/(a**3*(S*S+U*U))*moment(k,occupation*energy)
    check(np.max(ratio)<5.27e-6,'probe size')
    decreases = (np.diff(numbers,axis=0)<0).sum(axis=0)
    drops = (np.diff(momenta,axis=0)<0).sum(axis=0)
    print('stretch',row['stretch'],'number decreases',decreases,'momentum decreases',drops)
    print('step, DOP853, grid, cutoff, I-grid, I-interpolation, I-cutoff',
          step,diff,quad,cut,spacing,clip,edge)
    print('coherent over dephased range',min(numbers[:,2]/numbers[:,3]),
          max(numbers[:,2]/numbers[:,3]),'maximum probe ratio',max(ratio))
    for j,t in enumerate(bg.edges[1:]):
        yield {s:row[s] for s in ('case','stretch','drag','q0')} | dict(
            turn=j+1,sigma=t,a=a[j],K=bg.Kj[j],number=numbers[j,2],
            number_dephased=numbers[j,3],number_gaussian=numbers[j,4],
            momentum=momenta[j,2],momentum_dephased=momenta[j,3],
            momentum_gaussian=momenta[j,4],probe_over_scalar=ratio[j],
            k_peak=peaks[j,0],k_peak_dephased=peaks[j,1],k_peak_gaussian=peaks[j,2],
            occ_05=occupation[j,256],occ_10=occupation[j,512],
            occ_15=occupation[j,768],occ_20=occupation[j,1024],
            number_b0=numbers[j,0],number_b1=numbers[j,1],
            momentum_b0=momenta[j,0],momentum_b1=momenta[j,1],
            I2=I[j,0],I4=I[j,1],width=bg.width[j],k_test=k[i],
            change=delta[j,i],sqrt_actual=math.sqrt(full[j,5,i]),
            sqrt_gaussian=math.sqrt(full[j,6,i]))


def main(write=False):
    rows = [q for r in histories() for q in evaluate(r)]
    keys = list(rows[0])
    target = HERE / 'dirac.csv'
    if write:
        with target.open('w',newline='') as f:
            out = csv.DictWriter(f, fieldnames=keys,lineterminator='\n')
            out.writeheader()
            for q in rows:
                out.writerow({k:v if isinstance(v,str) else format(v,'.13g')
                              for k,v in q.items()})
    with target.open(newline='') as f:
        saved = list(csv.DictReader(f))
    check(len(rows)==len(saved)==128 and list(saved[0])==keys,'table structure')
    for old,new in zip(saved,rows,strict=True):
        for name,value in new.items():
            check(old[name]==value if isinstance(value,str) else
                  math.isclose(float(old[name]),value,rel_tol=2.e-8,abs_tol=1.e-9),
                  ('Dirac table',name,new['turn']))
    print('Verified',len(rows),'Dirac rows')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)

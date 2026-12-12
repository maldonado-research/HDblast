"""March outgoing donor rays through returning null dust in a symmetric 5D gap."""
import argparse
import json
from math import exp, log, sinh, sqrt
from pathlib import Path
import runpy

import numpy as np

PREVIOUS = "HDBLAST_RESONANT_CAPTURE_20261212"


def setup(research):
    live = runpy.run_path(str(research/PREVIOUS/"live/check.py"))
    return live, live["prior"](research)


def cumulative(z, step):
    """Cumulative trapezoids with endpoint derivative corrections on a uniform mesh."""
    y = np.empty_like(z)
    y[0] = 0.
    np.cumsum(z[1:]+z[:-1], out=y[1:])
    if len(z) >= 3:
        left2 = -3*z[0]+4*z[1]-z[2]
        y[1] -= (z[2]-z[0]-left2)/12
        y[2:] -= (3*z[2:]-4*z[1:-1]+z[:-2]-left2)/12
    return y*(.5*step)


def at_radius(r, target):
    """Local cubic interpolation on the moving radial grid. Return zero before contact."""
    if target <= r[0]:
        return lambda z: 0.
    if target >= r[-1] or len(r) < 4:
        raise ArithmeticError("Surface crossing or unresolved front")
    i = max(0, min(len(r)-4, np.searchsorted(r, target)-2))
    a,b,c,d = r[i:i+4]-target
    weights = (-b*c*d/((a-b)*(a-c)*(a-d)), -a*c*d/((b-a)*(b-c)*(b-d)),
               -a*b*d/((c-a)*(c-b)*(c-d)), -a*b*c/((d-a)*(d-b)*(d-c)))
    return lambda z: sum(w*x for w,x in zip(weights,z[i:i+4]))


def march(launch, potential, port, n, escape=1., trace=False):
    source, end, R0, alpha0, front, mu0 = launch
    if source.fraction != .5 or not 0 <= escape <= 1 or port.orthogonal != 0:
        raise ValueError("Review normalization or response")
    h = end/n
    q = np.arange(n+1)/n
    labels = end*q*(.125+.875*q)
    scale = .125+1.75*q
    modes = np.array([source.state(s) for s in labels])
    base = .5*source.energy*(1+np.sum(modes*modes,axis=1))
    signed = -modes[:,2:]@source.g
    powers = .5*source.energy*signed**2
    # z holds donor R, regular rapidity, absorbed proper energy, wall t,a,H,phi,u,r,
    # energy ledgers W, returned, friction, work and three geometric ledgers.
    z = np.zeros(17)
    z[:6] = R0, alpha0, 0., 0., front["a"], front["H"]
    f = np.zeros((4,17))
    rays = np.zeros((2,n+1))
    slopes = np.zeros((4,2,n+1))
    Q = np.zeros(n+1)
    J = np.zeros(n+1)
    rec = []
    radial_error = 0.
    delay_rate = np.zeros(n+1)
    optical = 0.
    diag = {}
    for k in range(n+1):
        if k:
            # Predict. The early steps and young rays have fewer prior derivatives.
            ab = ([1.],[1.5,-.5],[23/12,-16/12,5/12],[55/24,-59/24,37/24,-9/24])[min(3,k-1)]
            guess = z+h*sum(w*f[i] for i,w in enumerate(ab))
            trial = rays[:,:k]+h*sum(w*slopes[i,:,:k] for i,w in enumerate(ab))
            trial[:,-1] = rays[:,k-1]+h*slopes[0,:,k-1]
            if k>1:
                trial[:,-2] = rays[:,k-2]+h*(1.5*slopes[0,:,k-2]-.5*slopes[1,:,k-2])
        else:
            guess, trial = z, rays[:,:0]
        for it in range(3 if k else 1):
            R,alpha,absorbed,t,a,H,phi,u,rad = guess[:9]
            E = base[k]+absorbed
            v = sqrt(1+R**2)*sinh(alpha+log(E/source.energy))
            beta = sqrt(1+R**2+v*v)
            ms = 4*E*(beta-E/R**2)
            bp, bm = beta-2*E/R**2+v, beta-2*E/R**2-v
            V, slope = potential.potential(phi)[:2]
            e, p = V+.5*u*u+rad, -V+.5*u*u+rad/3
            bw, aw = a*(1+e+H), a*(1+e-H)
            b = port.b(phi)
            # Propagate each return ray from its wall label to this outgoing cut.
            if it == 0:
                pair = np.empty((2,k+1))
            pair[:,:k] = trial
            pair[:,k] = a,aw
            radius, A = pair
            hit = at_radius(radius,R)
            # Only the newest value in these two arrays is implicit in the cut integral.
            g = bp*exp(-optical)/bw
            j = signed[k]*sqrt(source.energy/a**3)*g
            Q[k] = sqrt(.5*a**3*escape)*(j-b*u)
            J[k] = 4*Q[k]**2*scale[k]/g
            massdiff = cumulative(J[:k+1]*A,h)
            mass = ms+massdiff-hit(massdiff)
            metric = 1+radius**2-mass/radius**2
            denom = radius**2*metric
            depth = cumulative(J[:k+1]*A/denom,h)
            C = bp*np.exp(hit(depth)-depth)
            optical = depth[-1]-hit(depth)
            g = C[-1]/bw
            j = signed[k]*sqrt(source.energy/a**3)*g
            F = j*j
            missed = (j-b*u)**2
            L = escape*missed
            mw = mass[-1]
            Ps = powers[k]
            received = hit(Q)**2*(hit(A)/bm)**2
            ds = np.array([v, -R*beta/(1+R**2)-2*E/R**3-2*received/E,received])
            wall = np.array([1., a*H, a**-2-2*mw/a**4-(1+e)*(3*u*u+4*rad)-F-L,
                             u, 2*b*j-(b*b+1+3*H)*u-slope,
                             (1-escape)*missed+u*u-4*H*rad,
                             a**3*F, a**3*L, a**3*u*u, -3*H*a**3*p,
                             -2*a**3*(bw*F-aw*L)])/g
            deriv = np.r_[ds,wall, -4*Ps*bp+4*received*bm, 4*Ps*(bp-C[-1]),a**3*aw*L/g]
            deriv *= scale[k]
            edges = scale[k]*np.array([-.5*metric/C,4*Ps*A*C/denom])
            if k and it<2:
                am = ([.5,.5],[5/12,8/12,-1/12],[9/24,19/24,-5/24,1/24])[min(2,k-1)]
                guess = z+h*(am[0]*deriv+sum(w*f[i] for i,w in enumerate(am[1:])))
                trial = rays[:,:k]+h*(am[0]*edges[:,:k]+sum(w*slopes[i,:,:k] for i,w in enumerate(am[1:])))
                trial[:,-1] = rays[:,k-1]+.5*h*(edges[:,k-1]+slopes[0,:,k-1])
                if k>1:
                    trial[:,-2] = rays[:,k-2]+h/12*(5*edges[:,k-2]+8*slopes[0,:,k-2]-slopes[1,:,k-2])
        f[1:] = f[:-1]
        slopes[1:,:,:k] = slopes[:-1,:,:k]
        f[0] = deriv
        slopes[0,:,:k+1] = edges
        z = guess
        rays[:,:k+1] = pair
        if (bp<=0 or bm<=0 or min(a-R,g,aw,bw)<=0 or np.min(metric)<=0 or
                np.any(np.diff(radius)<=0) or received < -1e-7):
            raise ArithmeticError(("Bad ray",k,R,a,g,received))
        delay_rate[k] = scale[k]/g
        if k>=8 and k%32==0:
            # Cross-check the radial null constraint away from one-sided endpoints.
            lo = max(2, np.searchsorted(radius,R)+2)
            if k-lo >= 2:
                derivative = ((radius[lo-2:k-3]-radius[lo+2:k+1])
                              +8*(radius[lo+1:k]-radius[lo-1:k-2]))/(12*h)
                predicted = .5*metric[lo:k-1]*delay_rate[lo:k-1]/A[lo:k-1]
                radial_error = max(radial_error,float(np.max(abs(derivative/predicted-1))))
        W,ret,damp,work,dmu_w,dmu_s,cross,I = z[9:]
        errors = dict(energy=abs(a**3*e-W+ret-work),
                      wall_mass=abs(mw-mu0-dmu_w), donor_mass=abs(ms-mu0-dmu_s),
                      junction=abs(a**4*(H*H+a**-2-e*(2+e))-mw))
        for key, val in errors.items():
            diag[key] = max(val,diag.get(key,0.))
        rec.append((labels[k], t, a, R, radius[0]-R, j, L, received, W, ret, absorbed, g,
                    optical, mw-ms, phi, H, u, rad, hit(labels)))
    table = np.asarray(rec)
    hit_index = np.searchsorted(-table[:,4],0.)
    segment = table[hit_index-2:hit_index+2]
    first_hit = at_radius(-segment[:,4],0.)(segment[:,0])
    result = dict(steps=n, a=a,H=H,phi=phi,u=u,r=rad,mu=mw,R=R,v=v,E=E,mu_s=ms,
                  g=g,t=t,W=W,returned=ret,damping=damp,work=work,absorbed=absorbed,cross=cross,I=I,
                  first_hit=first_hit,last_label=hit(labels),max_error=diag,radial_error=radial_error,
                  min_gap=np.min(table[:,2]-table[:,3]),peak_depth=np.max(table[:,12]),
                  max_H=np.max(table[:,15]),min_u=np.min(table[:,16]),min_rad=np.min(table[:,17]),
                  peak_return_power=np.max(table[:,7]))
    if trace:
        result["profile"] = table[::max(1,n//128)].tolist()
    return result


def calculate(research):
    live, old = setup(research)
    p,port = old["Parameters"](),live["Port"]()
    cases = {}
    for name in ("center","half_positive"):
        launch = old["prepare"](research,name)
        cases[name] = {label:march(launch,p,port,steps,trace=label=="fine")
                       for label,steps in (("coarse",2048),("medium",4096),("fine",8192))}
        cases[name]["retained"] = march(launch,p,port,2048,escape=0.)
    return cases


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),indent=2,sort_keys=True,allow_nan=False)+"\n")

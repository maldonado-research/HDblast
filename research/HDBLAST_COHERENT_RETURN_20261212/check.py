"""Coherent return to a finite two-oscillator donor with a common switch-off window."""
import argparse
from hashlib import sha256
import json
from math import exp, log, sinh, sqrt
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent/"HDBLAST_RETURN_FEEDBACK_20261212"
NEG, POS = -1.134765625, 1.8154296875


def inputs():
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ")
        if sha256((HERE.parent/name).read_bytes()).hexdigest() != digest:
            raise ValueError("Historical input changed: "+name)
    exp = runpy.run_path(str(PREVIOUS/"scan/check.py"))["Experiment"](HERE.parent)
    post = runpy.run_path(str(PREVIOUS/"post/check.py"))
    return exp, post


def march(launch, potential, port, n, eta, gap, taper=0.):
    """Extend the previous outgoing solver by driven oscillator and energy equations."""
    at_radius, cumulative = gap["at_radius"], gap["cumulative"]
    escape = 1.
    source, end, R0, alpha0, front, mu0 = launch
    if source.fraction != .5 or not 0 <= taper <= 1 or port.orthogonal != 0:
        raise ValueError("Review normalization or response")
    h = end/n
    q = np.arange(n+1)/n
    labels = end*q*(.125+.875*q)
    scale = .125+1.75*q
    c = np.r_[0.,0.,source.g]
    se = sqrt(source.energy/2)
    if not -1 <= eta <= 1:
        raise ValueError("Amplitude fraction outside passive range")
    # z holds donor R, regular rapidity, incident proper energy, wall t,a,H,phi,u,r,
    # energy ledgers W, returned, friction, work and three geometric ledgers.
    # Indices 17:21 driven and 23:27 free oscillations, 21 emitted energy,
    # 22 integrated squared change in signal, 27 energy in the coherent channel.
    z = np.zeros(28)
    z[23:27] = source.y0
    z[17:21] = source.y0
    z[:6] = R0, alpha0, 0., 0., front["a"], front["H"]
    f = np.zeros((4,28))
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
        d = min(1.,max(0.,(end-labels[k])/(taper*end))) if taper else 1.
        gate = d**3*(10-15*d+6*d*d)
        response = gate*eta
        out_c = gate*c
        matrix = .5*(source.matrix-source.matrix.T-np.outer(out_c,out_c))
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
            y = guess[17:21]
            E = se**2*(1+np.dot(y,y))+absorbed-guess[27]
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
            # Q holds the signed departure amplitude. The hit clock maps it to the donor.
            incoming = hit(Q)*hit(A)/bm
            received = incoming**2
            signed = response*incoming - se*np.dot(out_c,y)
            Ps = signed**2
            free = guess[23:27]
            distortion = (signed + se*np.dot(out_c,free))**2
            dy = matrix@y + out_c*(response*incoming/se)
            # Only the newest value in these two arrays is implicit in the cut integral.
            g = bp*exp(-optical)/bw
            j = signed*sqrt(2/a**3)*g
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
            j = signed*sqrt(2/a**3)*g
            F = j*j
            missed = (j-b*u)**2
            L = escape*missed
            mw = mass[-1]
            ds = np.array([v, -R*beta/(1+R**2)-2*E/R**3-2*received/E,received])
            wall = np.array([1., a*H, a**-2-2*mw/a**4-(1+e)*(3*u*u+4*rad)-F-L,
                             u, 2*b*j-(b*b+1+3*H)*u-slope,
                             (1-escape)*missed+u*u-4*H*rad,
                             a**3*F, a**3*L, a**3*u*u, -3*H*a**3*p,
                             -2*a**3*(bw*F-aw*L)])/g
            deriv = np.r_[ds,wall, -4*Ps*bp+4*received*bm, 4*Ps*(bp-C[-1]),a**3*aw*L/g,
                          dy,Ps,distortion,matrix@free,response**2*received]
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
        W,ret,damp,work,dmu_w,dmu_s,cross,I = z[9:17]
        errors = dict(shape=abs(z[22]+se**2*np.dot(y-free,y-free)-z[27]),
                      proper=abs(E-source.energy-absorbed+z[21]),energy=abs(a**3*e-W+ret-work),
                      wall_mass=abs(mw-mu0-dmu_w), donor_mass=abs(ms-mu0-dmu_s),
                      junction=abs(a**4*(H*H+a**-2-e*(2+e))-mw))
        for key, val in errors.items():
            diag[key] = max(val,diag.get(key,0.))
        rec.append((labels[k], t, a, R, radius[0]-R, j, L, received, W, ret, absorbed, g,
                    optical, mw-ms, phi, H, u, rad, hit(labels), incoming, signed, se**2*np.dot(y,y)))
    table = np.asarray(rec)
    hit_index = np.searchsorted(-table[:,4],0.)
    segment = table[hit_index-2:hit_index+2]
    first_hit = at_radius(-segment[:,4],0.)(segment[:,0])
    result = dict(steps=n, a=a,H=H,phi=phi,u=u,r=rad,mu=mw,R=R,v=v,E=E,mu_s=ms,
                  g=g,t=t,W=W,distortion=z[22],admitted=z[27],taper=taper,stored=se**2*np.dot(y,y),emitted=z[21],final_power=Ps,
                  returned=ret,damping=damp,work=work,absorbed=absorbed,cross=cross,I=I,
                  first_hit=first_hit,last_label=hit(labels),max_error=diag,radial_error=radial_error,
                  min_gap=np.min(table[:,2]-table[:,3]),peak_depth=np.max(table[:,12]),
                  max_H=np.max(table[:,15]),min_u=np.min(table[:,16]),min_rad=np.min(table[:,17]),
                  peak_return_power=np.max(table[:,7]))
    return result


def case(exp, post, f, eta, taper, n):
    tail = march(exp.source(f), exp.p, exp.port, n, eta, exp.gap, taper)
    if (max(tail["max_error"].values()) > (9e-5 if n==2048 else 9e-6)
            or tail["max_H"]>=0 or tail["min_u"] < -1e-9 or tail["min_rad"] < -1e-12
            or tail["min_gap"] <= 0 or (taper and tail["final_power"]!=0)):
        raise ArithmeticError(("Check outgoing evolution", f, eta, taper, n, tail["max_error"]))
    z = [tail[k] for k in ("a","H","phi","u","r","mu","W","returned")]
    after = exp.classify(z)
    # Regression for these selected cases only.
    expected = f in (0.,1.) or (f==NEG and eta==-1)
    if (after["status"]=="turned") != expected:
        raise ArithmeticError(("Classification changed",f,eta,n,taper))
    values = dict(f=f,eta=eta,tail=tail,after=after)
    if n>=4096 and f==NEG:
        # A different post-pulse integration uses logarithmic variables.
        sol = post["evolve"](tail,True)
        if expected:
            crest, turn = sol["crest"], sol["bounce"]
            if (sol["status"]!="expanding_at_5000" or abs(turn["elapsed"]-after["turn"])>2e-6
                    or abs(crest["elapsed"]-after["crest"])>1e-8):
                raise ArithmeticError("Check long evolution")
            ret = (tail["returned"]+crest["returned"])/tail["W"]
            rad = (tail["damping"]+crest["damping"])/tail["W"]
            weighted = (1-.83134*eta**2)*ret+rad
            if not weighted < .03276 < ret+rad or (not taper and ret+rad <= .041):
                raise ArithmeticError("Revisit costs through the crest")
            values["continuation"] = dict(crest=crest,turn=turn,horizon=sol["horizon"],
                                           gross_fraction=ret+rad,weighted_fraction=weighted,
                                           late_radiation=sol["late"]["radiation_share"])
        elif (sol["status"]!="first_ascent_failed"
              or abs(sol["reverse"]["elapsed"]-after["reversal"])>1e-7):
            raise ArithmeticError("Check reversal")
    return values


def calculate(level):
    exp,post = inputs()
    cases = [(f,eta,0.) for f in (0.,1.,NEG,POS) for eta in (0,1,-1)]
    cases += [(f,eta,t) for t in (.1,.2,.4) for f in (NEG,POS) for eta in (1,-1)]
    if level==8192:
        cases = [c for c in cases if not c[2] or (c[2]==.2 and c[0]==NEG)]
    rows = []
    for f,eta,t in cases:
        row = case(exp,post,f,eta,t,level)
        rows.append(row)
        print(level,f,eta,t,row["after"]["status"],flush=True)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps",type=int,required=True,choices=(2048,4096,8192))
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    rows = calculate(args.steps)
    with args.output.open("x") as out:
        out.write(json.dumps(rows,sort_keys=True,allow_nan=False,indent=2)+"\n")

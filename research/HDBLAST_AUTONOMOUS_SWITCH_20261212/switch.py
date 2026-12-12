"""Outgoing rays and a two-oscillator source with a dynamical switch and load."""
import argparse
from hashlib import sha256
import json
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq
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


def switch(position, end, taper):
    """Remaining interaction strength and its position derivative."""
    d = (end-position)/(taper*end)
    if d >= 1:
        return 1., 0.
    if d <= 0:
        return 0., 0.
    return d**3*(10-15*d+6*d*d), -30*d*d*(1-d)**2/(taper*end)


def march(launch, potential, port, n, eta, gap, energy=.01, taper=1/3, horizon=1.25,
          prescribed=False, trace=False, line=False, mirror=None):
    """Use a fixed comparison cut after the switch. Closure is an event, not a deadline."""
    at_radius, cumulative = gap["at_radius"], gap["cumulative"]
    source, target, R0, alpha0, front, mu0 = launch
    if (source.fraction!=.5 or not 0 < taper < 1 or port.orthogonal!=0
            or not 0 < energy < source.energy/2 or abs(eta)!=1 or horizon < 1):
        raise ValueError("Review normalization or response")
    end = target*horizon
    h = end/n
    q = np.arange(n+1)/n
    labels = end*q*(.125+.875*q)
    scale = .125+1.75*q
    c = np.r_[0.,0.,source.g]
    se = sqrt(source.energy/2)
    generator = .5*(source.matrix-source.matrix.T)
    displacement = source.g/np.diag(generator[:2,2:])
    # Entries 0:17 have the same meanings as in the two-stream calculation.
    # Then y, emitted energy, Z, V, load heat, work on controller and mode work.
    # The last two slots integrate signed area and the squared force coefficient.
    initial_D = se*np.dot(displacement,source.y0[:2])
    # In the second-line variant slot 28 is the integrated absolute impulse,
    # followed by the internal line displacement and its work on the switch.
    z = np.zeros(31 if line else 29)
    z[17:21] = source.y0
    z[23] = 1.
    z[:6] = R0, alpha0, 0., 0., front["a"], front["H"]
    f = np.zeros((4,len(z)))
    rays = np.zeros((2,n+1))
    slopes = np.zeros((4,2,n+1))
    Q = np.zeros(n+1)
    J = np.zeros(n+1)
    if mirror:
        # Perfect reflection at fixed internal distance L. The round trip is 2L.
        length, sign = mirror
        shift = 2*length
        if not line or abs(sign)!=1 or shift < 5*np.max(np.diff(labels)):
            raise ValueError("Unresolved delay")
        outgoing = np.zeros(n+1)
        source_times = labels-shift
        onset = (1-taper)*target
        times = np.flatnonzero(source_times>onset)
        idx = np.searchsorted(labels,source_times[times])[:,None] + np.arange(-2,2)
        knots = labels[idx]
        weights = np.ones_like(knots)
        for j in range(4):
            for i in range(4):
                if i != j:
                    weights[:,j] *= (source_times[times]-knots[:,i])/(knots[:,j]-knots[:,i])
        if (idx[:,3] >= times).any():
            raise ArithmeticError("Delay requires future data")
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
        I_line = 0.
        if mirror and source_times[k]>onset:
            m = k-times[0]
            I_line = sign*(weights[m] @ outgoing[idx[m]])
        for it in range(3 if k else 1):
            R,alpha,absorbed,t,a,H,phi,u,rad = guess[:9]
            y = guess[17:21]
            Z, speed, heat, work_switch, work_modes = guess[22:27]
            gate, slope_gate = switch(Z,target,taper)
            gamma = (1-gate)/(1+gate)
            kinetic = energy*speed**2
            stored = se**2*np.dot(y,y)
            # A prescribed path uses a work reservoir at the donor.
            controller = energy+work_switch if prescribed else kinetic
            E = se**2-energy+stored+controller+heat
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
            U = eta*incoming
            D = se*np.dot(displacement,y[:2])
            Dspeed = se*np.dot(c,y)
            l = (Z-(1-taper)*target)/(taper*target)
            coupling = slope_gate*D
            if line:
                # Evaluate 1-h through the reflected polynomial near onset.
                gamma = l**3*(10-15*l+6*l*l)/(1+gate) if 0 < l < 1 else gamma
                kappa = sqrt(gamma)
                slope_kappa = -slope_gate/(kappa*(1+gate)**2) if 0 < l < 1 else 0.
                coupling += slope_kappa*guess[29]
            switch_rate = coupling*speed if line else slope_gate*speed*D
            w = (2*U-gate*Dspeed-switch_rate)/(1+gamma)
            if mirror:
                w -= 2*kappa*I_line/(1+gamma)
                outgoing[k] = I_line+kappa*w
            signed = w-U
            Ps = signed**2
            force = coupling*w
            acc = 0. if prescribed else force/(2*energy)
            # h_Z²/gamma has a finite limit (zero) at both endpoints.
            norm = 0.
            if 0 < l < 1:
                norm = (900*l*(1-l)**4*(1+gate)/(10-15*l+6*l*l))*(D/(taper*target))**2
            dy = generator@y+c*(gate*w/(2*se))
            # Only the newest value in these two arrays is implicit in the cut integral.
            g = bp*exp(-optical)/bw
            j = signed*sqrt(2/a**3)*g
            Q[k] = sqrt(.5*a**3)*(j-b*u)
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
            L = missed
            mw = mass[-1]
            ds = np.array([v, -R*beta/(1+R**2)-2*E/R**3-2*received/E,received])
            wall = np.array([1., a*H, a**-2-2*mw/a**4-(1+e)*(3*u*u+4*rad)-F-L,
                             u, 2*b*j-(b*b+1+3*H)*u-slope,
                             u*u-4*H*rad,
                             a**3*F, a**3*L, a**3*u*u, -3*H*a**3*p,
                             -2*a**3*(bw*F-aw*L)])/g
            deriv = np.r_[ds,wall, -4*Ps*bp+4*received*bm, 4*Ps*(bp-C[-1]),a**3*aw*L/g,
                          dy,Ps,speed,acc,gamma*w*w,force*speed,gate*Dspeed*w,
                          U-signed-gamma*w,norm]
            if line:
                deriv[27:29] = U-signed, abs(force)
                deriv[24] = gamma*w*w+2*kappa*w*I_line
                deriv = np.r_[deriv,2*I_line+kappa*w,slope_kappa*guess[29]*w*speed]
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
        errors = dict(area=abs(z[27]+initial_D-gate*D-(kappa*z[29] if line else 0)),controller=abs(controller-energy-work_switch),
                      modes=abs(stored-se**2-work_modes),
                      proper=abs(E-source.energy-absorbed+z[21]),energy=abs(a**3*e-W+ret-work),
                      wall_mass=abs(mw-mu0-dmu_w), donor_mass=abs(ms-mu0-dmu_s),
                      junction=abs(a**4*(H*H+a**-2-e*(2+e))-mw))
        for key, val in errors.items():
            diag[key] = max(val,diag.get(key,0.))
        rec.append((labels[k], t, a, R, radius[0]-R, Z, speed, controller,
                    work_switch, gate, heat, stored, signed, W, ret, phi, H, u, rad, received, g, incoming, D))
    table = np.asarray(rec)
    def event_position(position):
        interval = np.flatnonzero(table[:,5]>=position)
        if not len(interval):
            return None
        i = int(interval[0])
        if not i:
            return 0.
        data = table[i-1:i+1]
        path = CubicHermiteSpline(data[:,0],data[:,5],data[:,6])
        return brentq(lambda s: float(path(s))-position,*data[:,0],xtol=1e-15)
    closure = event_position(target)
    clock = CubicHermiteSpline(labels, table[:,1], 1/table[:,20])
    hit_index = np.searchsorted(-table[:,4],0.)
    segment = table[hit_index-2:hit_index+2]
    first_hit = at_radius(-segment[:,4],0.)(segment[:,0])
    # Root times within steps for diagnostic purposes only.
    position_path = CubicHermiteSpline(labels,table[:,5],table[:,6])
    def crossings(fun, samples):
        return [brentq(fun,labels[i],labels[i+1],xtol=1e-15)
                for i in np.flatnonzero(samples[1:]*samples[:-1]<0)]
    reversals = crossings(position_path.derivative(),table[:,6])
    lower = (1-taper)*target
    exits = crossings(lambda s: position_path(s)-lower,table[:,5]-lower)
    if closure is not None and speed>0:
        state = "closed"
    elif Z<lower and speed<0:
        state = "open_exit"
    else:
        state = "pending"
    result = dict(steps=n, a=a,H=H,phi=phi,u=u,r=rad,mu=mw,R=R,v=v,E=E,mu_s=ms,
                  g=g,t=t,W=W,stored=stored,emitted=z[21],final_power=Ps,
                  returned=ret,damping=damp,work=work,absorbed=absorbed,
                  energy=energy,eta=eta,taper=taper,horizon=horizon,prescribed=prescribed,
                  start=event_position((1-taper)*target),target=target,closure=closure,
                  coast=None if closure is None else float(t-clock(closure)),
                  position=Z,speed=speed,heat=heat,control_work=work_switch,
                  min_speed=np.min(table[:,6]),min_control=np.min(table[:,7]),
                  max_control=np.max(table[:,7]),peak_work=np.max(abs(table[:,8])),
                  status=state, reversal_times=reversals,open_exit=exits[-1] if state=="open_exit" else None,
                  signed_area=z[27],initial_D=initial_D,switch_norm2=z[28],
                  speed_bound=sqrt(max(0.,heat*z[28]))/(2*energy),
                  first_hit=first_hit,last_label=hit(labels),max_error=diag,radial_error=radial_error,
                  min_gap=np.min(table[:,2]-table[:,3]),peak_signed=np.max(table[:,12]),
                  max_H=np.max(table[:,16]),min_u=np.min(table[:,17]),min_rad=np.min(table[:,18]),
                  peak_return_power=np.max(table[:,19]))
    if line:
        del result["switch_norm2"], result["speed_bound"]
        result.update(load_displacement=z[29],line_work=z[30],impulse=z[28])
    if mirror:
        # An empty line stores one round trip of outgoing power.
        from scipy.integrate import cumulative_simpson
        integrated = cumulative_simpson(outgoing**2, x=labels, initial=0.)
        old = CubicHermiteSpline(labels,integrated,outgoing**2)(np.maximum(0.,source_times))
        error = np.max(abs(integrated-old-table[:,10]))
        result.update(line_energy_error=error, min_load=np.min(table[:,10]), front=onset+shift)
    if trace:
        result["history"]=table
    return result


def classify(exp,tail):
    if "front" in tail or tail["closure"] is None or tail["speed"]<=0 or tail["final_power"]>1e-18:
        return dict(status="no_postpulse_test")
    after = exp.classify([tail[k] for k in ("a","H","phi","u","r","mu","W","returned")])
    for key in ("turn","crest","reversal","gate"):
        if key in after:
            after[key] += tail["coast"]
    return after

NEAR = (-1.10,-1.12,-1.15,-1.17)


def scenarios():
    # name, mixture, sign, initial switch budget, final sampling time, imposed path
    for f in (NEG,0.,1.,POS):
        for sign in (-1,1):
            yield ("reference",f,sign,.01,1.25,False)
    for energy,sign,horizon in ((.001,-1,1.25),(.001,1,1.25),(.0003,-1,1.25),
                                (.003,1,1.25),(.003,1,1.75),(.002,1,1.75)):
        yield ("lower_budget",NEG,sign,energy,horizon,False)
    for sign in (-1,1):
        yield ("imposed",NEG,sign,.01,1.25,True)
    for f in NEAR:
        for sign in (-1,1):
            yield ("prediction",f,sign,.001,1.25,False)


def run_one(exp, case, n):
    name,f,eta,energy,horizon,prescribed = case
    t = march(exp.source(f),exp.p,exp.port,n,eta,exp.gap,
              energy=energy,horizon=horizon,prescribed=prescribed)
    if (t["min_u"] < -1e-9 or t["max_H"]>=0 or t["min_rad"] < -1e-11
            or t["min_gap"]<=0 or t["min_control"]<0 or t["heat"]<0):
        raise ArithmeticError(("Illumination assumptions failed",case,n))
    after = classify(exp,t)
    print(n,name,f,eta,energy,horizon,t["status"],after["status"],
          t["min_speed"],max(t["max_error"].values()),flush=True)
    return dict(group=name,f=f,eta=eta,tail=t,after=after)


def calculate(n):
    exp, _ = inputs()
    return [run_one(exp,case,n) for case in scenarios()]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps",type=int,required=True,choices=(2048,4096,8192))
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    rows = calculate(args.steps)
    with args.output.open("x") as out:
        out.write(json.dumps(rows,sort_keys=True,allow_nan=False,indent=2)+"\n")

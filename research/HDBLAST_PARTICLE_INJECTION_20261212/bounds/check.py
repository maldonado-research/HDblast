"""Bound direct cold pair production by a sweep over emitter-to-mass ratios."""
import argparse
import json
from math import log, sinh, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp


Q = .010
LOG4 = log(4.)
MODES = ("one_line", "two_lines", "band")
CELLS = 2**18


def ray_table(field, research, name, cells, fine):
    """Recover the donor and receiver along each outgoing ray on the cold reference."""
    params = field["Parameters"]()
    source, duration, r0, alpha0, front, mu0 = field["prepare"](research, name)
    e0 = source(0.)[0]
    initial = [front["a"], front["H"], 0., 0., 0., 0., r0, alpha0, front["tau"], 0.]

    def flux(s,y):
        a,h,phi,u,b,r,R,alpha = y[:8]
        E,P = source(s)
        v = sqrt(1+R*R)*sinh(alpha+log(E/e0))
        beta = sqrt(1+R*R+v*v)
        mu = 4*E*(beta-E/R**2)
        bs = beta+v-2*E/R**2
        e = params.potential(phi)[0]+.5*u*u+b+r
        g = bs/(a*(1+e+h))
        rates = np.asarray(field["material"](params,y,mu,2*P*g*g/a**3))/g
        return [*rates,v,-R*beta/(1+R*R)-2*E/R**3,1/g,2*P*g]

    sol = solve_ivp(flux,(0,duration),initial,dense_output=True,method="DOP853",
                    rtol=4e-13 if fine else 2e-11,atol=5e-16 if fine else 1e-14,
                    max_step=duration/(800 if fine else 200))
    if not sol.success:
        raise ArithmeticError(sol.message)
    grid = np.linspace(0.,duration,cells+1)
    a,h,phi,u,b,r,R,alpha,tau,energy = sol.sol(grid)
    z = (source.coefficients@np.exp(source.lam[:,None]*grid)).real
    E = source.energy*(1-source.fraction+source.fraction*(z*z).sum(axis=0))
    bs = np.sqrt(1+R*R)*np.exp(alpha)*E/e0 - 2*E/R**2
    x = phi/params.width
    e = params.height*x*x*(3-2*x)+.5*u*u+b+r
    g = bs/(a*(1+e+h))
    mu = a**4*(h*h+a**-2-e*(2+e))
    if not (4.5<min(a.min(),R.min()) and max(a.max(),R.max())<5 and
            np.max(np.abs(h))<.05 and e.min()>=-1e-14 and e.max()<.02 and
            np.max(np.abs(u))<.2 and mu.min()>0 and mu.max()<23 and
            phi.min()>-1e-14 and x.max()<1 and g.min()>.8 and g.max()<2.2 and
            source.fraction==.5 and np.dot(source.g,source.g)<18100 and
            np.max(source.matrix[:2,2:])<6100 and params.coupling==5500 and
            params.damping==1 and 1.5*params.height/params.width<16):
        raise ArithmeticError("Reference outside the derivative bounds")
    m = np.exp(-params.coupling*phi)
    lower = np.log(g/np.hypot(m,Q*4.7/a))
    upper = np.log(g/m)
    cdf = np.maximum.accumulate(energy)
    if np.max(np.abs(cdf-energy))>1e-12:
        raise ArithmeticError("Negative deposited energy")
    return grid, lower, upper, cdf/cdf[-1], dict(deposited=energy[-1],tail=tau[-1],
                                                mu=mu[-1],first_g=g[0],last_g=g[-1])


def choices(mode,left,right,weight):
    if mode=="two_lines":
        if np.max(right-left)>=LOG4:
            raise ArithmeticError("Two intervals for a cell overlap")
        return np.r_[left,left+LOG4],np.r_[right,right+LOG4],np.tile(weight,2)
    if mode=="band":
        return left,right+LOG4,weight
    return left,right,weight


def peak(left,right,weight):
    """A closed interval includes both endpoints, so coincident starts precede ends."""
    active = (left<=right) & (weight>0)
    edges = np.r_[left[active],right[active]]
    signed = np.r_[weight[active],-weight[active]]
    index = np.argsort(edges,kind="stable")
    cumulative = np.cumsum(signed[index])
    return float(cumulative.max())


def enclose(grid, lower, upper, cdf):
    dt = grid[1]
    padding = 1e9*dt*dt/8 + 4*dt + 2e-10
    weight = np.diff(cdf)
    outer = np.minimum(lower[:-1],lower[1:])-padding, np.maximum(upper[:-1],upper[1:])+padding
    inner = np.maximum(lower[:-1],lower[1:])+padding, np.minimum(upper[:-1],upper[1:])-padding
    result = {}
    for mode in MODES:
        lo = peak(*choices(mode,*inner,weight))
        hi = peak(*choices(mode,*outer,weight))
        if not 0 <= lo <= hi <= 1+1e-12:
            raise ArithmeticError("Bad deposition interval")
        result[mode] = dict(lower=lo,upper=hi)
    return result


def example(grid,lower,upper,cdf,mode,ratio):
    """Display all connected pieces of a piecewise-linear interpolation, including gaps."""
    windows = []
    for shift in ([0.,LOG4] if mode=="two_lines" else [0.]):
        target = log(ratio)-shift
        top = upper+LOG4 if mode=="band" else upper
        cuts = [grid[0],grid[-1]]
        for curve in (lower,top):
            hit = np.flatnonzero((curve[1:]>=target)!=(curve[:-1]>=target))
            for i in hit:
                d = (target-curve[i])/(curve[i+1]-curve[i])
                cuts.append(grid[i]+d*(grid[i+1]-grid[i]))
        cuts.sort()
        for start,stop in zip(cuts,cuts[1:]):
            s = .5*(start+stop)
            if np.interp(s,grid,lower)<=target<=np.interp(s,grid,top):
                w = np.interp(stop,grid,cdf)-np.interp(start,grid,cdf)
                windows.append(dict(start=start,stop=stop,share=w))
    windows.sort(key=lambda entry: entry["start"])
    if any(a["stop"]>b["start"] for a,b in zip(windows,windows[1:])):
        raise ArithmeticError("Intervals counted twice")
    return dict(mode=mode,mass_ratio=ratio,windows=windows,share=sum(w["share"] for w in windows))


def calculate(research):
    prior = research/"HDBLAST_PULSE_STORAGE_20261212/field"
    field = runpy.run_path(str(prior/"check.py"))
    reference = json.loads((prior/"results.json").read_bytes())["cases"]
    result = {}
    for name in ("center","half_positive"):
        grid,lower,upper,cdf,end = ray_table(field,research,name,CELLS,True)
        old = reference[name]["pulse"]
        if max(abs(old[k]-end[k]) for k in ("deposited","tail","mu"))>2e-9:
            raise ArithmeticError("Wrong cold reference")
        coarse = ray_table(field,research,name,CELLS//4,False)
        errors = [float(np.max(abs(truth[::4]-test))) for truth,test in
                  zip((lower,upper,cdf),coarse[1:4])]
        if max(errors)>1e-10:
            raise ArithmeticError("Unresolved thresholds or fluence")
        brackets = {}
        for step in (4,2,1):
            brackets[str(CELLS//step)] = enclose(grid[::step],lower[::step],upper[::step],cdf[::step])
        best = brackets[str(CELLS)]
        if not(best["one_line"]["upper"]<.0034 and best["two_lines"]["upper"]<.0034 and
               .99998<best["band"]["lower"]<=best["band"]["upper"]<.99999):
            raise ArithmeticError("Changed reference conclusions")
        near_peak = 1.047548 if name=="center" else 1.059307
        examples = []
        for mode,X in [("one_line",1.10),("two_lines",4.40),("band",4.19),("band",4.4),
                       ("one_line",near_peak),("two_lines",4*near_peak),("one_line",4.2),
                       ("two_lines",4.2),("band",4.2)]:
            case = example(grid,lower,upper,cdf,mode,X)
            test = example(*coarse[:4],mode,X)
            case["coarse_difference"] = abs(test["share"]-case["share"])
            if len(test["windows"])!=len(case["windows"]) or case["coarse_difference"]>4e-6:
                raise ArithmeticError("Unresolved illustrative intervals")
            if case["share"]>best[mode]["upper"]+1e-10:
                raise ArithmeticError("Illustrative overlap violates envelope")
            examples.append(case)
        if len(examples[0]["windows"])<2:
            raise ArithmeticError("Missing separated windows")
        result[name] = dict(reference=end,refinement=errors,brackets=brackets,examples=examples)
    return dict(q_limit=Q,cases=result)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),indent=2,sort_keys=True,allow_nan=False)+"\n")

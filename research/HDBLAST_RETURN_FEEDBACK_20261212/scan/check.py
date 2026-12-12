"""Compare fixed-drive reflection with coupled return on common launch data."""
import argparse
import json
from math import sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline


class Experiment:
    def __init__(self, research):
        self.gap = runpy.run_path(str(Path(__file__).resolve().parents[1]/"coupled/check.py"))
        self.live, old = self.gap["setup"](research)
        self.p, self.port = old["Parameters"](), self.live["Port"]()
        self.launch = old["prepare"](research,"center")
        rows = json.loads((research/self.gap["PREVIOUS"]/"scan/results.json").read_bytes())["mixtures"]
        self.angles = {r["factor"]: r["angle"] for r in rows}
        self.cache = {}

    def source(self, f):
        src = self.launch[0]
        start = self.angles[0.]
        angle = start + f*(self.angles[1.]-start)
        if abs(self.angles.get(f,angle)-angle)>1e-13:
            raise ArithmeticError("Archived launch changed")
        donor = type(src)(src.energy, angle, float(src.matrix[0,2]), src.g, src.fraction)
        return donor, *self.launch[1:]

    def rhs(self, z, j):
        a, h, phi, u, r, mu = z[:6]
        v, slope = self.p.potential(phi)[:2]
        e = v+u*u/2+r
        b = self.port.b(phi)
        F, L = j*j, (j-b*u)**2
        return [a*h, a**-2-2*mu/a**4-(1+e)*(3*u*u+4*r)-F-L, u,
                2*b*j-(b*b+1+3*h)*u-slope, u*u-4*h*r,
                -2*a**4*((1+e+h)*F-(1+e-h)*L), a**3*F, a**3*L]

    def fixed(self, launch, stride):
        info, _ = self.live["pulse"](launch, self.p, self.port, True, True, stride)
        t, drive = np.array(info["profile"]).T[:2]
        wave = CubicSpline(t, drive)
        a0, h0 = (launch[4][k] for k in ("a", "H"))
        start = [a0, h0, 0., 0., 0., launch[5], 0., 0.]
        pulse = solve_ivp(lambda s,z: self.rhs(z,float(wave(s))), (0.,t[-1]), start,
                          method="DOP853",rtol=3e-13,atol=2e-16,max_step=t[-1]*stride/1024)
        if not pulse.success or min(pulse.y[3]) < -1e-9 or max(pulse.y[1])>=0:
            raise ArithmeticError("Illumination unresolved")
        return pulse.y[:,-1]

    def classify(self, z):
        a,h,phi,u,r,mu,W,ret = z
        e = self.p.potential(phi)[0]+u*u/2+r
        # Project the tail onto the junction constraint, keeping H.
        mu0 = a**4*(h*h+a**-2-e*(2+e))
        if u<=0 or phi>=self.p.width or h>=0 or abs(mu-mu0)>1e-4:
            raise ArithmeticError("Check the tail")
        tail = [a,h,phi,u,r,mu0,W,ret]

        def reversal(t,z): return z[3]
        reversal.terminal = True
        reversal.direction = -1
        post = solve_ivp(lambda s,z: self.rhs(z,0.), (0.,25.), tail,method="DOP853",
                         events=(lambda s,z: z[2]-self.p.width,
                                 lambda s,z: z[2]-self.p.width-self.p.shoulder,
                                 lambda s,z: z[1], reversal),
                         rtol=3e-13,atol=2e-16,max_step=.04)
        if not post.success:
            raise ArithmeticError(post.message)
        events = post.t_events
        out = dict(W=W,returned=ret,tail_phi=phi,tail_speed=u,mu_shift=mu0-mu)
        if post.status:
            if post.y[2,-1]>=self.p.width or any(len(t) for t in events[:3]):
                raise ArithmeticError("Unresolved reversal")
            return dict(out,status="fell_back",reversal=post.t[-1],shortfall=self.p.width-post.y[2,-1])
        if (not all(len(t)==1 for t in events[:3]) or post.y[1,-1]<=0 or min(post.y[3])<=0
                or not 0<events[0][0]<events[1][0]<events[2][0]<25):
            raise ArithmeticError("Unresolved turn")
        return dict(out,status="turned",crest=events[0][0],kinetic=.5*post.y_events[0][0,3]**2,
                    gate=events[1][0],turn=events[2][0],radius=post.y_events[2][0,0],H25=post.y[1,-1])

    def run(self, f, mode, resolution):
        key = f,mode,resolution
        if key not in self.cache:
            launch = self.source(f)
            if mode=="fixed":
                z = self.fixed(launch,resolution)
            else:
                out = self.gap["march"](launch,self.p,self.port,resolution)
                if out["min_u"] < -1e-9 or out["max_H"]>=0:
                    raise ArithmeticError("Check coupled ascent")
                z = [out[k] for k in ("a","H","phi","u","r","mu","W","returned")]
            self.cache[key] = self.classify(z)
        return self.cache[key]


def calculate(research):
    obj = Experiment(research)
    out = dict(grid=[],edges={})
    resolutions = {"fixed":(2,1),"coupled":(1024,2048)}
    for f in obj.angles:
        row = dict(factor=f,angle=obj.angles[f])
        for mode, levels in resolutions.items():
            coarse,fine = [obj.run(f,mode,n) for n in levels]
            if coarse["status"]!=fine["status"]:
                raise ArithmeticError("Grid classification changed")
            row[mode] = fine
            row[mode+"_change"] = {k:abs(fine[k]-coarse[k]) for k in fine if k!="status"}
        out["grid"].append(row)
    # Work outwards along either side of the two design points.
    for side,start,stop in (("negative",-1.,-1.25),("positive",1.75,2.)):
        results = {}
        for mode,n in (("fixed",1),("coupled",2048)):
            inside,outside = start,stop
            if (obj.run(inside,mode,n)["status"]!="turned" or
                    obj.run(outside,mode,n)["status"]!="fell_back"):
                raise ArithmeticError("Review end brackets")
            path = []
            for _ in range(7):
                f = (inside+outside)/2
                event = obj.run(f,mode,n)
                path.append(dict(factor=f,**event))
                if event["status"]=="turned":
                    inside=f
                else:
                    outside=f
            results[mode] = dict(turned=inside,fell_back=outside,path=path)
        x,y = results["coupled"]["fell_back"],results["fixed"]["turned"]
        if abs(x)<abs(y):
            f = (x+y)/2
            example = {"factor":f}
            for mode,levels in (("fixed",(2,1)),("coupled",(2048,4096,8192))):
                example[mode]={str(n):obj.run(f,mode,n) for n in levels}
            results["comparison"] = example
        out["edges"][side] = results
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),indent=2,sort_keys=True,allow_nan=False)+"\n")

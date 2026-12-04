"""A conditional late no-crossing certificate after the density clock is fully open."""
import argparse, json, runpy
from pathlib import Path
from math import exp, sqrt
import numpy as np


def check(row, research):
    late=runpy.run_path(str(research/'HDBLAST_DYNAMIC_RESERVOIR_20261204/density/wall.py'))
    init,p=row["final"],row["prepared"]
    V0=.111
    z=np.array(row['transfer'])@np.array(p['slow_unit_quadratures'])
    w=late['DensityWall'](init,V0,p['slow_energy'],z)
    out={}
    for rtol in (4e-10,8e-11):
        sol=w.solve(12.,rtol=rtol)
        if any(len(e) for e in sol.t_events[:3]): raise ValueError("Requires an accepted uncrossed failed case")
        y=sol.y[:,-1]
        a,_,_,_,_,sheet,_,dust,*_=w.background(12.,y)
        g,gn=late['gate'](y[0],w.dust0)
        xx=y[1]/w.F
        # Taylor-expand the exact quartic factor about the saddle. Every
        # addend is nonnegative on the entire side xx<=b of the false basin.
        delta=w.b-xx
        if delta<0: raise ArithmeticError("Endpoint is beyond the saddle")
        eV=w.A*xx**2*(w.b*(2-w.b)/12 + (2-w.b)*delta/6 + delta*delta/4)
        source=2*p['slow_energy'] * np.dot(y[12:14],y[12:14]) / a**3
        avail=eV + .5*y[2]**2 + y[3] + sheet + source
        barrier=V0*w.b**3*(2-w.b)/(1-2*w.b)
        phi=init['phi']+y[19]
        drift=abs(init['pi']*exp(-3*y[0]))/(3*sqrt(V0*(2+V0)-1/a**2))
        if not (g==1 and gn==0 and y[6]>=0 and 0.06<phi-drift<=phi+drift<.36
                and min(y[3],sheet,eV,source)>=0 and 0<=avail<barrier):
            raise ArithmeticError("Conditions for a future no-crossing bound failed")
        out[str(rtol)]=dict(radius=a,dust=dust,clock=g,phi=phi,remaining_phi_drift_bound=drift,
            scalar_kinetic=.5*y[2]**2, excess_potential=eV, radiation=y[3],sheet=sheet,
            source_energy_density=source,available_density=avail,barrier=barrier,
            available_over_barrier=avail/barrier)
    ratios=[r["available_over_barrier"] for r in out.values()]
    if max(ratios)>=1.e-8 or abs(ratios[1]-ratios[0])>1e-4*max(ratios):
        raise ArithmeticError("Numerical no-crossing margin or convergence check failed")
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--research',required=True,type=Path)
    source=p.add_mutually_exclusive_group(required=True)
    source.add_argument('--row',type=Path)
    source.add_argument('--joint',type=Path)
    p.add_argument('--output',required=True,type=Path)
    args=p.parse_args()
    research=args.research.resolve()
    if args.row is not None:
        result=check(json.loads(args.row.read_bytes()),research)
    else:
        runs=json.loads(args.joint.read_bytes())["rows"]
        failed={k:r for k,r in runs.items() if r.get("receiver",{}).get("primary",{}).get("first_saddle",0) is None}
        if set(failed)!={"quad_mesh_half_positive","oct_mesh_half_positive"}:
            raise ArithmeticError("Expected both uncrossed half-positive matched controls")
        result={"rows":{k:check(r,research) for k,r in sorted(failed.items())}}
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')

"""Local shooting for a prescribed final radius and expansion rate after radiation transfer.

The shooting coordinates (a0,H0) avoid loss of smoothness at H0=0. The initial
bulk mass follows from the junction constraint for the full launch energy.
"""

import argparse
import json
import runpy
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"core"))
from moving import G1,G2,Geometry,Receiver,propagate


def initial_mass(a,h,copies,energy):
    e=copies*energy/a**3
    return a**4*(h*h+1./a**2-e*(2.+e))


def prepare(data,copies,prep,a,h,tight):
    u0=data["initial_energy_per_copy"]
    mu=initial_mass(a,h,copies,u0)
    geom=Geometry("shoot",copies,mu,"shoot",a,h)
    model=Receiver(data,geom,"smooth_even")
    theta=data["preparation_angles"][prep]
    z=np.zeros(15)
    z[0],z[1],z[6],z[7]=np.cos(theta),np.sin(theta)/4.,a,h
    charge=propagate(model,z,0.,7*pi,True,tight)
    sixth=charge.t_events[0][-1]
    coast=propagate(model,charge.y_events[0][-1],sixth,sixth+2*pi,False,tight)
    when=coast.t_events[0][0]
    opening=model.snapshot(when,coast.y_events[0][0],False)
    return mu,opening


def port(energy,omega,copies,opening,cycles,ramp,tight):
    r=4./omega
    # Bare energy quadratures, relative to undebited per-copy U0.
    qp=np.array(opening["quadratures"])
    z0=np.r_[qp[:,0],qp[:,1], opening["a"],opening["H"],opening["mu"],0.,0.,0.]
    def field(s,z):
        x,u,y,px,pu,py,a,h,m=z[:9]
        t=np.clip(s/(2*pi*ramp),0.,1.)
        b=t**3*(10.-15*t+6*t*t)
        j=G1*px+G2*pu
        F=copies*energy*b*b*j*j/a**3
        q=x*x+u*u+y*y
        p=px*px+pu*pu+py*py
        e=copies*energy*(q+p)/a**3
        pressure=copies*energy*(q-p)/(3.*a**3)
        hc=h/(2.*omega)
        smooth=1./a**2-3.*(1.+e)*(e+pressure)-2*m/a**4
        return (px-hc*x,4.*pu-hc*u,r*py-hc*y,
                -x+hc*px-G1*b*b*j/(2*omega),-4.*u+hc*pu-G2*b*b*j/(2*omega),
                -r*y+hc*py,a*h/omega,
                (smooth-F)/omega,
                2*a**4*(1.+e-h)*F/omega, F*a**3/omega,F/omega,smooth/omega)
    def mass_zero(s,z):
        return z[8]
    mass_zero.direction=1.
    sol=solve_ivp(field,(0.,2*pi*cycles),z0,method="DOP853",rtol=2e-12 if tight else 3e-10,
                  atol=1e-14 if tight else 1e-12,max_step=.08 if tight else .24,
                  dense_output=True,events=mass_zero)
    if not sol.success:
        raise ArithmeticError(sol.message)
    samples=sol.sol(np.linspace(0.,2*pi*cycles,129))
    x,u,y,px,pu,py,a,h,m,fluence,recoil,gravity=samples
    e=copies*energy*(x*x+u*u+y*y+px*px+pu*pu+py*py)/a**3
    constraint=h*h+1./a**2-e*(2.+e)-m/a**4
    last=sol.y[:,-1]
    qend=x[-1]**2+u[-1]**2+y[-1]**2
    pend=px[-1]**2+pu[-1]**2+py[-1]**2
    pressure=copies*energy*(qend-pend)/(3*a[-1]**3)
    flux=copies*energy*(G1*px[-1]+G2*pu[-1])**2/a[-1]**3
    hdot=1./a[-1]**2-3.*(1+e[-1])*(e[-1]+pressure)-2*m[-1]/a[-1]**4-flux
    change_budget_error=float(np.max(np.abs(h-opening["H"]+recoil-gravity)))
    if change_budget_error>1e-9:
        raise ArithmeticError("Integrated expansion-rate budget did not close")
    return dict(port_recoil_integral=last[10],port_smooth_gravity_integral=last[11],
                max_integrated_H_budget_error=change_budget_error,final_Hdot=hdot,final_pressure=pressure,final_outgoing_flux=flux,
                final_high_energy=energy*(x[-1]**2+u[-1]**2+px[-1]**2+pu[-1]**2),
                final_radius=last[6],final_H=last[7],final_mu=last[8],end_density=e[-1],
                final_slow_energy=energy*(last[2]**2+last[5]**2),
                shell_energy_radiated=last[9],min_mu=float(m.min()),minimum_metric_f=float(min(1.+a*a-m/(a*a))),
                max_friedmann_residual=float(np.max(np.abs(constraint))),
                time_to_first_mass_zero=(float(sol.t_events[0][0])/omega if len(sol.t_events[0]) else None))


def forward(data,copies,prep,x,cycles,ramp,tight):
    a0,h0=map(float,x)
    m0,opening=prepare(data,copies,prep,a0,h0,tight)
    r=port(data["initial_energy_per_copy"],data["omega_high1"],copies,opening,cycles,ramp,tight)
    return dict(**r,initial_radius=a0,initial_H=h0,initial_mu=m0,
                opening_radius=opening["a"],opening_H=opening["H"],opening_slow_energy=opening["slow_energy"],
                opening_time=opening["t"],opening_quadratures=opening["quadratures"],
                physical_launch=bool(m0>=0.))


def residual(row):
    return np.array([row["final_radius"]-2.,row["final_H"]])


def solve_case(data,copies,prep,cycles,ramp,start):
    def calc(x,tight=False):
        return forward(data,copies,prep,x,cycles,ramp,tight)
    solution=root(lambda x:residual(calc(x)),start,method="hybr",options={"xtol":5e-10})
    if not solution.success and np.linalg.norm(solution.fun,ord=np.inf)>2e-8:
        raise ArithmeticError(solution.message)
    x=solution.x
    final=calc(x,True)
    err=residual(final)
    if max(abs(err))>1e-8 or final["max_friedmann_residual"]>1e-8:
        raise ArithmeticError("Inverse shot did not meet the registered terminal tolerances")
    return x,final


def local_test(data,copies,prep,point):
    a,h=map(float,point)
    energy=data["initial_energy_per_copy"]
    m=initial_mass(a,h,copies,energy)
    delta=[.0001,.0005]
    out={}
    def evaluate(da,dm):
        aa=a+da
        mm=m+dm
        e=copies*energy/aa**3
        H=sqrt(e*(2+e)+mm/aa**4-1./aa**2)
        shot=forward(data,copies,prep,(aa,H),8.,1.,False)
        return residual(shot)
    columns=[]
    for j,(step,label) in enumerate(zip(delta,("a0","mu0"))):
        dv=np.zeros(2);dv[j]=step
        minus=evaluate(*(-dv));plus=evaluate(*dv)
        columns.append((plus-minus)/(2*step))
        out[label]=dict(step=step,minus_residual=minus.tolist(),plus_residual=plus.tolist())
    matrix=np.column_stack(columns)
    if abs(np.linalg.det(matrix))<.01:
        raise ArithmeticError("Numerically singular local shooting map")
    return dict(residual_definition=["a_end-2","H_end"],columns=["a0","mu0"],
                matrix=matrix.tolist(),determinant=float(np.linalg.det(matrix)),
                neighbors=out)


def parent_check(row, data, copies, cycles, port_function):
    state=dict(a=row["opening_radius"],H=row["opening_H"],mu=row["initial_mu"],
               quadratures=row["opening_quadratures"])
    reference=port_function(state,copies,cycles=cycles,width=1.,enabled=True,rtol=5e-11)
    independently=reference["final"]
    differences={k:abs(row[name]-independently[k]) for k,name in
                 (("a","final_radius"),("H","final_H"),("mu","final_mu"))}
    differences["recoil"]=abs(row["port_recoil_integral"]-reference["recoil"])
    differences["smooth_gravity"]=abs(row["port_smooth_gravity_integral"]-reference["smooth_H_change"])
    differences["slow_energy"]=abs(row["final_slow_energy"]-independently["slow_energy"])
    differences["comoving_emission"]=abs(row["shell_energy_radiated"]-reference["emitted_comoving"])
    # High donor amplitudes fall extremely far below their launch values.
    # The comparison uses a relative error for their tiny positive remainder.
    high_energy_relative=abs(row["final_high_energy"]/independently["high_energy"]-1.)
    if max(differences.values())>2e-8 or high_energy_relative>1e-5:
        raise ArithmeticError(f"Forward port implementation disagrees: {differences}")
    return dict(absolute=differences,high_energy_relative=high_energy_relative)


def calculate(data,port_function):
    results={}
    for copies in (1,2):
        for prep in data["preparation_angles"]:
            point,primary=solve_case(data,copies,prep,8.,1.,[2.,.05])
            primary["terminal_residual"]=residual(primary).tolist()
            primary["cross_check_against_forward_port"]=parent_check(primary,data,copies,8.,port_function)
            primary["neighborhood"]=local_test(data,copies,prep,point)
            primary["period_sensitivity"]={}
            for cycles in (4,12):
                unchanged=forward(data,copies,prep,point,cycles,1.,True)
                _,retuned=solve_case(data,copies,prep,cycles,1.,point)
                retuned["terminal_residual"]=residual(retuned).tolist()
                retuned["cross_check_against_forward_port"]=parent_check(retuned,data,copies,cycles,port_function)
                primary["period_sensitivity"][str(cycles)]=dict(
                    unchanged_primary_launch=unchanged,local_root_for_new_terminal_time=retuned)
            if (primary["physical_launch"]!=(copies==1) or primary["final_Hdot"]>=0 or
                    primary["minimum_metric_f"]<=0 or primary["initial_H"]<=0):
                raise ArithmeticError("Unexpected benchmark launch class or terminal geometry")
            results[f"k{copies}_{prep}"]=primary
    return dict(target_radius=2.,target_H=0.,primary_periods=8,unblocking_periods=1,
                maximum_parent_mass_if_empty_at_target=4.,runs=results)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--port",type=Path,default=HERE.parent/"port/check.py",
                   help="Independent forward port implementation")
    args=p.parse_args()
    data=json.loads(args.input.read_text())
    forward_port=runpy.run_path(str(args.port))["run_port"]
    results=calculate(data,forward_port)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(results,sort_keys=True,indent=2,allow_nan=False)+"\n")

"""Validate the production C++ angular density against projected four-spinor amplitudes."""
import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def load(path):
    tag=path.stem
    spec=importlib.util.spec_from_file_location(tag,path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def interpolate(xs,cs,x):
    loc=np.clip(np.searchsorted(xs,x,side='right')-1,0,len(xs)-2)
    t=(np.log(x)-np.log(xs[loc]))/(np.log(xs[loc+1])-np.log(xs[loc]))
    return cs[loc]+np.clip(t,0,1)*(cs[loc+1]-cs[loc])


def exact(spin,repair,pr,x,z):
    state,b=repair.decompose(spin,pr,x)
    waves=repair.completions(spin,x,state,b)
    orig=repair.differential(spin,x,z)
    beta=np.sqrt(1-4*spin.m**2/x**2)
    d1=np.moveaxis(np.array([[spin.wigner(1,i,o,z) for i in spin.LAMBDA] for o in spin.LAMBDA]),-1,0)
    calc=lambda a: np.sum(abs(a)**2,axis=(1,2))/(4*spin.G2**2)
    densities=np.stack([calc(orig+48*np.pi/beta*d1*(waves[model]-waves['original'])) for model in ('phase','K')])
    return densities, calc(orig), waves


def angular_probe(spin,repair,dt,table_path,probe):
    pr=spin.Projection(40,1)
    zs=np.array([-1.,-1+1.e-10,-.999,-.8,-.12,0.,.28,.8,.995,1-1.e-8,1.])
    energies=[2.01*spin.m,.01,.5,.95,.9829594597352044,1.,1.0179,2.,5.,10.,30.,60.,100.,256.]
    zvals=np.r_[zs,pr.z]
    points=np.array([(x,z) for x in energies for z in zvals])
    query=''.join(f'{x:.17g} {z:.17g}\n' for x,z in points)
    out=subprocess.run([str(probe),str(table_path)],input=query,text=True,capture_output=True,check=True)
    measured=np.fromstring(out.stdout,sep=' ').reshape(len(energies),len(zvals),2)
    if not np.all(np.isfinite(measured) & (measured>0)):
        raise ArithmeticError('A sampled differential rate is nonpositive or nonfinite')
    weight=pr.kernel[0,0,0]
    coarse=spin.Projection(28,1)
    rows=[]
    maxima=dict(relative_point_density=0.,relative_integrated_rate=0.,quadrature_refinement=0.,
                direct_coefficient_relative_to_amplitude=0.)
    def moments(x,z,weight,dens):
        norm=spin.G2**2/(32*np.pi*x*x)
        return np.array([weight@dens,(weight*1.5*(1-z*z))@dens])*norm
    for i,x in enumerate(energies):
        direct,born,waves=exact(spin,repair,pr,x,zvals)
        errors=np.max(abs(measured[i].T/direct-1),axis=1)
        direct_coarse,_,_=exact(spin,repair,coarse,x,coarse.z)
        source=dt.coefficients(x)
        names=('phase','K')
        for k,name in enumerate(names):
            reconstructed=(spin.G2*np.sqrt(1-4*spin.m**2/x**2)*x/(48*np.pi))*dt.matrix(*source[k])
            maxima['direct_coefficient_relative_to_amplitude']=max(maxima['direct_coefficient_relative_to_amplitude'],
                float(np.linalg.norm(reconstructed-(waves[name]-waves['original']),2)))
        born_mom=moments(x,pr.z,weight,born[len(zs):])
        record=dict(x=x,original_total=float(born_mom[0]),original_quadrupole=float(born_mom[1]))
        for k,name in enumerate(names):
            direct_mom=moments(x,pr.z,weight,direct[k,len(zs):])
            sampled_mom=moments(x,pr.z,weight,measured[i,len(zs):,k])
            coarse_mom=moments(x,coarse.z,coarse.kernel[0,0,0],direct_coarse[k])
            rel=abs(sampled_mom/direct_mom-1)
            max_quad=float(np.max(abs(coarse_mom/direct_mom-1)))
            maxima['relative_point_density']=max(maxima['relative_point_density'],float(errors[k]))
            maxima['relative_integrated_rate']=max(maxima['relative_integrated_rate'],float(max(rel)))
            maxima['quadrature_refinement']=max(maxima['quadrature_refinement'],max_quad)
            record[name]=dict(total=float(direct_mom[0]),quadrupole=float(direct_mom[1]),
                total_relative_change=float(direct_mom[0]/born_mom[0]-1),
                quadrupole_relative_change=float(direct_mom[1]/born_mom[1]-1),
                max_cpp_differential_relative_error=float(errors[k]),max_cpp_moment_relative_error=float(max(rel)))
        rows.append(record)
    if (maxima['relative_point_density']>5e-5 or maxima['relative_integrated_rate']>5e-5
            or maxima['quadrature_refinement']>2e-9 or maxima['direct_coefficient_relative_to_amplitude']>5e-12):
        raise ArithmeticError(maxima)
    return dict(angles_per_energy=len(zvals),rows=rows,max_errors=maxima)


def grid_check(dt,xs,cs):
    max_c_error=np.zeros(2)
    max_s_error=np.zeros(2)
    # If E is the interpolation error in S and exact S is unitary,
    # ||S_interp^dagger S_interp-I|| <= 2||E||+||E||^2.
    for xa,xb in zip(xs[:-1],xs[1:]):
        for f in (.125,.5,.875):
            x=np.exp(np.log(xa)+f*(np.log(xb)-np.log(xa)))
            diff=interpolate(xs,cs,x)-dt.coefficients(x)
            c_error=dt.frobenius(diff)
            beta=np.sqrt(max(0.,(x-2*dt.M)*(x+2*dt.M)))/x
            s_error=2*beta*dt.G2*x*c_error/(48*np.pi)
            max_c_error=np.maximum(c_error,max_c_error)
            max_s_error=np.maximum(s_error*(2+s_error),max_s_error)
    return dict(c_interpolation_error=max_c_error.tolist(),unitarity_residual_upper_at_probes=max_s_error.tolist())


def main(args):
    here=Path(__file__).resolve().parent
    spin=load(args.previous/'spin/waves.py')
    repair=load(args.previous/'repair/repair.py')
    header_dir=(args.header_dir or here.parent/'live').resolve()
    dt=load(header_dir/'dress_table.py')
    table=np.loadtxt(args.table)
    xs=table[:,0]
    cs=table[:,1:].copy().view(np.complex128).reshape(len(xs),2,5)
    coarse_x=dt.nodes(1)
    coarse_c=np.array([dt.coefficients(x) for x in coarse_x])
    low=grid_check(dt,coarse_x,coarse_c)
    fine=grid_check(dt,xs,cs)
    if max(fine['unitarity_residual_upper_at_probes'])>2e-5:
        raise ArithmeticError(fine)
    with tempfile.TemporaryDirectory() as tmp:
        probe=Path(tmp)/'read_kernel'
        subprocess.run(['c++','-std=c++17','-O2','-I',str(header_dir),str(here/'read_kernel.cpp'),'-o',str(probe)],check=True)
        angular=angular_probe(spin,repair,dt,args.table,probe)
    result=dict(energy_nodes=len(xs),min_x=float(xs.min()),max_x=float(xs.max()),
        coefficient_frobenius_ceilings=dt.frobenius(cs).max(axis=0).tolist(),
        interpolation_probe_fractions=[.125,.5,.875],coarse_grid=low,production_grid=fine,
        cpp_vs_four_spinors=angular)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--table',type=Path,required=True)
    cli.add_argument('--header-dir',type=Path)
    cli.add_argument('--previous',type=Path,required=True)
    cli.add_argument('--output',type=Path,required=True)
    main(cli.parse_args())

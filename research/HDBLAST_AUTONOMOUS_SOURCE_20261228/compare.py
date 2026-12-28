"""Reconstruct the material and test both laws with and without a reflected wave."""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0,str(Path(__file__).resolve().parent))
from source import solve, Material, e


def reconstruct():
    reference = solve(640,8352,stop=.522)
    # Include two extra clock samples to avoid extrapolating on the perturbed path.
    y = reference[::16]
    rows = np.column_stack([y[k] for k in ('chi','V','D','B')])
    table = np.loadtxt(Path(__file__).with_name('material.csv'),delimiter=',',skiprows=1)
    error = np.max(abs(rows-table),axis=0)
    assert max(error)<1.e-10
    print('Reconstruction differences',error,flush=True)


def examine(n, spring, eta, z):
    assert min(z['pc'])>.46 and min(z['V'])>2.8e-5
    assert min(z['sigma']-2*z['V']-4*1.e-6*(e/z['s'])**2)>.1
    assert min(z['J'])>=-1.e-11 and min(z['rho'])>=0 and min(np.diff(z['R']))>0
    errs = np.array([max(abs(z[k])) for k in ('Es','Ms','Mr','K','ledger','charge')])
    assert np.all(errs < [2.e-7,1.e-6,5.e-5,3.e-7,1.e-9,6.e-7]),errs
    assert z['R'][0]<4.5<z['R'][-1] and min(np.diff(z['R']))>0
    density = float(CubicSpline(z['R'],z['rho'])(4.5))
    print(n,spring,eta,'s, J, R, rho at 4.5, min U, min pc',z['s'][-1],z['J'][-1],
          z['R'][-1],density,min(z['V']),min(z['pc']))
    print('  charge density, heat, work, retained',z['Q'][-1],z['heat'][-1],
          z['expansion'][-1],z['rho'][-1]*z['R'][-1]**3)
    print('  max source energy, source mass, receiver mass, expansion, wall energy, charge errors',errs,flush=True)
    return density,errs


def experiment(n):
    law = Material()
    answers = []
    for spring in (0,200):
        a,b = [solve(n,13*n,law,spring,eta) for eta in (0.,.05)]
        d0,err0 = examine(n,spring,0.,a)
        d1,err1 = examine(n,spring,.05,b)
        response = (b['s'][-1]-a['s'][-1],d1/d0-1)
        reference_error = max(abs(a['s']-e))
        assert reference_error < 5.e-7
        assert max(abs(a['J']-b['J'])[a['time']<.15]) < 1.e-8
        sign = 1 if spring==0 else -1
        assert sign*response[0]>3.e-5 and sign*response[1]>.0003
        print('  reference radius error, change in s, fractional density change',
              reference_error,*response,flush=True)
        answers.append((response,np.maximum(err0,err1)))
    return np.array([q[0] for q in answers]),np.array([q[1] for q in answers])


if __name__=='__main__':
    reconstruct()
    low,le = experiment(160)
    mid,me = experiment(320)
    high,he = experiment(640)
    assert np.all(abs(high-mid)<abs(mid-low))
    assert np.all(he[:,[2,3,5]]<le[:,[2,3,5]]/20)
    print('Grid and sign tests passed')

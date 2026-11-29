"""Reinsert two exactly elastic spin-one amplitudes into the unlike-charge angular kernel."""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre


def load_module(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def decompose(spin, projection, x):
    pole, background, _ = projection.matrices(x)
    # The finite-mass pole is rank one. Extract its normalized vector up to an irrelevant sign.
    projector = np.real(pole[1]/spin.pole_eigenvalue(x))
    _, states = np.linalg.eigh((projector+projector.T)/2)
    return states[:,-1], np.real(background[1])


def completions(spin, x, state, background, strength=1., pole_enabled=True):
    s = x*x
    y = strength * spin.WIDTH*(s+2*spin.m**2)*np.sqrt(1-4*spin.m**2/s)
    d = (s-1)/y
    eye = np.eye(len(state))
    b = strength*background
    eigenvalues, eigenvectors = np.linalg.eigh(b)
    u = (eigenvectors*np.exp(1j*np.arctan(eigenvalues)))@eigenvectors.T
    p = np.outer(state,state)
    pole = -p/(d+1j) if pole_enabled else 0.*p
    product = u @ (eye+2j*pole) @ u
    # (I-iB-ikP)^(-1), k=-1/d. The rank-one expression is regular at d=0.
    inverse = np.linalg.inv(eye-1j*b)
    if pole_enabled:
        right = inverse @ state
        inverse += np.outer(right,right)/(1j*d-state@right)
    cayley = 2*inverse-eye
    return dict(original=pole+b, pole=pole, phase=(product-eye)/(2j), K=(cayley-eye)/(2j))


def differential(spin, x, z):
    s = x*x
    beta = np.sqrt(1-4*spin.m**2/s)
    ds = s-1+1j*spin.WIDTH*(s+2*spin.m**2)*beta
    dt = -1-(s-4*spin.m**2)*(1-z)/2
    ns, nt = np.moveaxis(spin.angular_numerators(x,z),1,0)[:2]
    return spin.G2*(ns/ds-nt/dt[:,None,None])


def rates(spin, x, waves, n):
    z, weights = roots_legendre(n)
    s = x*x
    beta = np.sqrt(1-4*spin.m**2/s)
    original = differential(spin,x,z)
    d1 = np.array([[spin.wigner(1,inc,out,z) for inc in spin.LAMBDA] for out in spin.LAMBDA])
    inverse_projection = 48*np.pi*np.moveaxis(d1,-1,0)/beta
    values = {}
    for name in ('original','phase','K'):
        changed = original + inverse_projection*(waves[name]-waves['original'])
        density = np.sum(abs(changed)**2,axis=(1,2))/(128*np.pi*s)
        values[name] = dict(total=float(weights@density),
                            quadrupole=float((weights*1.5*(1-z*z))@density))
    return values


def compute(spin, x, projection):
    state, b = decompose(spin,projection,x)
    waves = completions(spin,x,state,b)
    values = rates(spin,x,waves,64)
    refined = rates(spin,x,waves,96)
    beta2 = 1-4*spin.m**2/x**2
    errors = dict(unitarity=0.,pole_recovery=0.,background_recovery=0.,
                  time_reversal=0.,quadrature=0.,total_norm_identity=0.)
    alone = completions(spin,x,state,np.zeros_like(b))
    bg = completions(spin,x,state,b,pole_enabled=False)
    eye = np.eye(4)
    for name in ('phase','K'):
        matrix = eye + 2j*waves[name]
        errors['unitarity'] = max(errors['unitarity'], float(np.linalg.norm(matrix.conj().T@matrix-eye,2)))
        errors['time_reversal'] = max(errors['time_reversal'],float(np.linalg.norm(matrix.T-matrix,2)))
        errors['pole_recovery'] = max(errors['pole_recovery'], float(np.linalg.norm(alone[name]-waves['pole'],2)))
        errors['background_recovery'] = max(errors['background_recovery'],
            float(np.linalg.norm(bg[name]-np.linalg.solve(eye-1j*b,b),2)))
        delta = 12*np.pi/(x*x*beta2)*(np.linalg.norm(waves[name])**2-np.linalg.norm(waves['original'])**2)
        errors['total_norm_identity'] = max(errors['total_norm_identity'],
            abs(values[name]['total']-values['original']['total']-delta)/values['original']['total'])
        for key in ('total','quadrupole'):
            values[name][key+'_fraction_change'] = values[name][key]/values['original'][key]-1
    for name in values:
        for key in ('total','quadrupole'):
            errors['quadrature'] = max(errors['quadrature'],abs(values[name][key]/refined[name][key]-1))
    return dict(x=x,cross_sections=values,checks=errors)


def born_check(spin, pr, x):
    state,b = decompose(spin,pr,x)
    sequence = []
    # Use the common linear term in the fixed-energy expansion, away from the resonance.
    y = spin.WIDTH*(x*x+2*spin.m**2)*np.sqrt(1-4*spin.m**2/(x*x))
    born = b - np.outer(state,state)*y/(x*x-1)
    for strength in (1.e-2,5.e-3,2.5e-3):
        waves = completions(spin,x,state,b,strength=strength)
        diffs = {name:float(np.linalg.norm(waves[name]-strength*born,2)) for name in ('phase','K')}
        sequence.append(dict(strength=strength,errors=diffs))
    for name in ('phase','K'):
        for old,new in zip(sequence[:-1],sequence[1:]):
            if not 3.98<old['errors'][name]/new['errors'][name]<4.02:
                raise ArithmeticError('Fixed-energy Born limit failed')
    return dict(x=x,sequence=sequence)


def run(spin):
    pr = spin.Projection(24,1)
    energies = [.9,.97,.9785169268076412,.9829594597352044,.9865034769975528,.995,
                1.,1.005,1.0179,1.03,1.1]
    rows = [compute(spin,x,pr) for x in energies]
    errors = {k:max(row['checks'][k] for row in rows) for k in rows[0]['checks']}
    if max(errors.values())>2.e-11:
        raise ArithmeticError(errors)
    return dict(units='M^-2',quadrupole_weight='1-P2(cos theta)',width=spin.WIDTH,
                max_errors=errors,rows=rows,born_limit=[born_check(spin,pr,x) for x in (.9,1.1)])


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--spin',type=Path,default=Path(__file__).resolve().parents[1]/'spin'/'waves.py')
    cli.add_argument('--output',type=Path,required=True)
    args = cli.parse_args()
    args.output.write_text(json.dumps(run(load_module(args.spin)),sort_keys=True,indent=2,allow_nan=False)+'\n')

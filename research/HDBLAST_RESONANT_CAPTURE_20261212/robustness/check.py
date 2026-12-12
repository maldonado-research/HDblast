"""Bound the response of the nonlinear scalar to short-gap waveform errors at fixed geometry."""
import argparse
import json
from math import exp, expm1, sqrt
from pathlib import Path
import runpy

import numpy as np


def propagation(radius, span, bmin, bmax):
    """L2 Volterra estimate from bulk.md. Here bmin and bmax bound B_w."""
    delta = 3*23.1*(4.70-radius)/(4*radius) * 3/(2*radius) * expm1(5*span)/5
    if not 0 < delta < 1:
        raise ArithmeticError("Volterra estimate failed")
    relative = sqrt(bmax/bmin)*delta/(1-delta)
    return dict(delta=delta, relative=relative, squared_error=relative**2*1.351/radius**3)


def exponent(trace, port, stride):
    t, j, bu, phi = np.asarray(trace)[::stride, :4].T
    if np.any(np.diff(t) <= 0) or t[0] != 0 or t[-1] >= .0085:
        raise ArithmeticError("Time grid")
    b = port.b(phi)
    u = bu/b
    low = np.maximum(0., 1e6*(abs(phi)-1e-4*t))
    high = 1e6*(abs(phi)+1e-4*t)
    bmin, bmax = port.b(high*1e-6), port.b(low*1e-6)
    m = np.clip(port.core, low, high)
    n = np.clip(port.scale, low, high)
    slope = 1e6*bmax*(.2*m/(m*m+port.core**2)+2*n/(n*n+port.scale**2))
    residual = np.maximum(abs(2*j-(b+bmax)*u), abs(2*j-(b+bmin)*u))
    integrand = t*(54000+slope*residual)
    return float(.5*np.sum(np.diff(t)*(integrand[:-1]+integrand[1:])))


def calculate(research):
    live = runpy.run_path(str(research/'HDBLAST_RESONANT_CAPTURE_20261212/live/check.py'))
    field = live['prior'](research)
    p, port = field['Parameters'](), live['Port']()
    if (port.gain, port.scale, port.core, port.orthogonal, p.height, p.width, p.shoulder,
            p.damping, p.m2) != (95., 69., .1, 0., .01272, .0012, .00003, 1., .0025):
        raise ValueError("Check constants for this receiver")
    direct = propagation(4.69, .002, 4.5, 4.9)
    extended = propagation(4.50, .010, 4., 5.)
    speed_error = sqrt(2*1.351/4.69**3)*2.5e-5*exp(2.5)
    phi_error = speed_error*.0085
    if not (direct['relative'] < 2.5e-5 and extended['squared_error'] < 1e-6 and
            speed_error < 5e-5 and phi_error < 4.3e-7):
        raise ArithmeticError("Waveform bounds")
    data = {}
    for name in ('center', 'half_positive'):
        launch = field['prepare'](research, name)
        row, state = live['pulse'](launch, p, port, fine=True, trace=True, trace_stride=1)
        a, h, phi, u, rad, received = state[:6]
        density = p.potential(phi)[0]+u*u/2+rad
        rest = launch[0](launch[1])[0]
        if not (row['min_donor_radius'] > 4.69 and row['min_gap'] > 0 and
                row['max_radius'] < 4.70 and row['min_bw'] > 4.5 and row['max_bw'] < 4.9
                and row['null_duration_upper'] < .002 and 9.39 < row['mu'] < 9.40
                and row['mu'] < launch[-1] < 22.1 and row['min_H'] > -.03 and row['max_H'] < 0
                and row['min_phi'] > -1e-6 and row['max_phi'] < .00093 and 0 < received < 1.351
                and -.014 < h < -.013 and .489 < rest < .49 and row['donor_speed'] < -.48
                and row['donor_radius'] > 4.69 and a > 4.69 and 0 < density < .0131 and rad > 0
                and .000925+4.3e-7 < phi < .000928-4.3e-7 and .060+5e-5 < u < .061-5e-5):
            raise ArithmeticError("Reference bounds")
        trace = row['profile']
        if len(trace) != 1025:
            raise ArithmeticError("Unexpected quadrature grid")
        exponents = {str(1024//step): exponent(trace, port, step) for step in (4, 2, 1)}
        if max(exponents.values()) >= 2.5 or abs(exponents['1024']-exponents['512']) > .02:
            raise ArithmeticError("Check reference quadrature")
        data[name] = dict(exponents=exponents, min_H=row['min_H'], rest=rest,
                          tail_phi=phi, tail_velocity=u, tail_density=density)
    start = .000925
    gate = p.width+p.shoulder
    vmin = p.potential(start)[0]
    if not (p.potential(.000928)[0] < p.potential(gate)[0] and
            1+2*port.b(start)**2 < 1.04 and sqrt(.061**2+2e-6) < .062):
        raise ArithmeticError("Ascent bounds")
    loss = 1.04*.062*(gate-start)+1e-6
    margin = vmin+.060**2/2-loss-p.height
    speed = sqrt(2*margin)
    time = (gate-start)/speed
    if not (speed > .0127 and time < .024):
        raise ArithmeticError("Gate bound")
    return dict(reference=data, direct=direct, extended=extended,
                velocity_error=speed_error, displacement_error=phi_error,
                post_loss=loss, kinetic_margin=margin, speed_lower=speed, time_upper=time)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--research', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False)+'\n')

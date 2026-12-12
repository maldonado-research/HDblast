"""Resolve an isotropic comoving momentum spectrum through the first turnaround."""
import argparse
import json
from math import sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import quad
from scipy.special import kve, roots_legendre


def velocity_moment(y):
    """Energy-weighted squared speed, with y = m divided by physical momentum width."""
    z = .25*y*y
    return 1 - 2*z*(1-kve(0,z)/kve(1,z))


def direct_moment(y):
    def integral(power):
        def integrand(p):
            return p**power*np.exp(-.5*p*p)/sqrt(p*p+y*y)
        return quad(integrand, 0., np.inf, epsabs=2e-13, epsrel=1e-12)[0]
    q4 = integral(4)
    return q4/(q4+y*y*integral(2))


def spectrum_type(base, order):
    if order:
        points, weights = roots_legendre(order)
        q2 = (5*(points+1))**2
        measure = weights*q2*np.exp(-.5*q2)

    class Spectrum(base):
        def speed_squared(self, a, phi):
            if not self.momentum:
                return 0.
            # The single-momentum model gives s²/(s²+m²) at physical width s.
            reference = super().speed_squared(a, phi)
            y2 = (1-reference)/reference
            if order:
                energy = np.sqrt(y2+q2)
                return np.dot(measure,q2/energy)/np.dot(measure,energy)
            return velocity_moment(sqrt(y2))

    return Spectrum


def simulate(field, launch, width, order=0, fine=False):
    params = spectrum_type(field["Parameters"],order)(momentum=width)
    row = field["model"](launch,params,fine=fine,full=False)
    end = row["exit"]
    answer = dict(width=width, quadrature_nodes=order, status=row["status"],
                  end_phi=end["phi"], end_velocity=end["u"], end_delay=end["t"],
                  end_particle_pressure_ratio=params.speed_squared(end["a"],end["phi"])/3,
                  end_particle_density=end["B"], peak_phi_during_pulse=row["pulse"]["max_phi_during_pulse"],
                  initial_particle_pressure_ratio=params.speed_squared(4.7,0.)/3,
                  pulse_mass_error=row["pulse"]["mass_residual"])
    if "bounce" in row:
        bounce = row["bounce"]
        answer.update(bounce_delay=bounce["t"], bounce_radius=bounce["a"],
                      bounce_potential_share=bounce["potential_share"], bounce_residual=bounce["constraint"])
    return answer


def calculate(research):
    field = runpy.run_path(str(research/"HDBLAST_PULSE_STORAGE_20261212/field/check.py"))
    launch = field["prepare"](research,"center")
    err = max(abs(velocity_moment(y)-direct_moment(y)) for y in (.02,.1,.25,1.,3.,10.,100.,200.,1000.))
    if err>2e-9:
        raise ArithmeticError("Momentum average differs from direct quadrature")
    cases = {str(w):simulate(field,launch,w) for w in (0.,.001,.005,.008,.01)}
    if cases["0.01"]["status"]!="first_ascent_failed" or any(
            cases[key]["status"]!="expanding_at_25" for key in ("0.0","0.001","0.005","0.008")):
        raise ArithmeticError("Unexpected change in first passage or turnaround")
    resolution = {}
    for w in (.005,.01):
        key = str(w)
        levels = [simulate(field,launch,w,n) for n in (8,16,32,64)]
        exact = cases[key]
        refined = simulate(field,launch,w,fine=True)
        fields = ["end_delay","end_particle_pressure_ratio","end_phi"]
        if "bounce_delay" in exact:
            fields.extend(("bounce_delay","bounce_radius"))
        def deviation(case):
            return max(abs(case[k]-exact[k]) for k in fields)
        errors = [deviation(case) for case in levels]
        resolution[key] = dict(orders=levels,absolute_deviations=errors,step_refinement=deviation(refined))
        if errors[-1]>1e-7 or deviation(refined)>1e-7:
            raise ArithmeticError("Unresolved momentum distribution or time evolution")
    return dict(moment_error=err,cases=cases,resolution=resolution)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),indent=2,sort_keys=True,allow_nan=False)+"\n")

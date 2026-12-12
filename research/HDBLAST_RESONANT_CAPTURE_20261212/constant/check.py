"""Necessary variation of scalar capture strength for a first turnaround."""
import argparse
import json
from math import exp, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.linalg import expm


A0, AMIN = 4.7, 4.69
MU, CAP = 9.388, .01323
S0, S1, END = .00065, .002, .010
YLOW, YHIGH = 1.83, 1.843
RADIATION = .084
PHI, HEIGHT, WIDTH = .0005, .01272, .0012


def recovery():
    """Integrate the largest available acceleration after radiation deposition."""
    ac = 2*RADIATION+sqrt(4*RADIATION**2+2*MU)
    integral = ((ac**-2-A0**-2)-MU*(ac**-4-A0**-4)
                -8*RADIATION/3*(ac**-3-A0**-3))
    if not (0 < integral < .0127**2 and sqrt(2*MU) < ac < A0):
        raise ArithmeticError("Turnaround budget")
    return integral


def envelope(source, n):
    # n equal intervals per 0.00005 of donor proper time.
    grid = np.linspace(0., S1, 40*n+1)
    i = 13*n
    x = np.array([source(s)[0]/source.energy for s in grid])
    modes = expm(grid[:, None, None]*source.matrix)@source.y0
    discrepancy = np.max(abs(x-(.5+.5*np.sum(modes**2, axis=1))))
    if (abs(grid[i]-S0) > 1e-18 or discrepancy > 1e-11 or x.min() <= .505
            or np.any(np.diff(x) > 1e-12)):
        raise ArithmeticError("Source history")
    low, high = np.maximum(.5, x-1e-9), np.minimum(1., x+1e-9)
    ds = np.diff(grid)
    # Cauchy on each cell in donor time. The redshift cancels in |j| dt.
    j_bound = np.sum(np.sqrt(2*.979*ds[:i]*(high[:i]-low[1:i+1])/AMIN**3))
    # Delivery measured in the receiver frame. Density upper bounds include compression.
    early = YLOW*.978*(1-high[i]**2)/A0**3
    w = YLOW*.978*(1-high[-1]**2)
    late = w/A0**3
    dt = ds/(YLOW*low[1:])
    emax = np.minimum(CAP, YHIGH*.979*(1-low[1:]**2)*A0**3/AMIN**6)
    phi_max = np.dot(dt, np.sqrt(2*emax))
    infall = .000045+late-.007*END
    if not (infall > .0127 and 0 < phi_max < PHI and early < late < CAP):
        raise ArithmeticError("Infall or displacement bound")

    rad_cap = RADIATION/AMIN**3
    # |u| lower bound on |phi| <= PHI. Negative displacements cost more potential.
    X = np.linspace(phi_max, PHI, 100*n+1)
    V = HEIGHT*(X/WIDTH)**2*(3+2*X/WIDTH)
    if not (late > rad_cap+V[-1]):
        raise ArithmeticError("Positive speed needed")
    speed = np.sqrt(2*(late-rad_cap-V))
    # The longest route crosses zero, starting from the far side of the interval.
    t_exit = dt.sum()+2*phi_max/speed[0]+np.sum(np.diff(X)/speed[1:])
    tail = (S1+(.00831-S1)/high[-1])/YHIGH
    if not t_exit < .0067 < .0078 < tail:
        raise ArithmeticError("Exit time")
    # Right endpoint lower sum for the scalar kinetic integral on the necessary excursion.
    kinetic = np.dot(np.diff(X), speed[1:])
    flux = YHIGH*.979*(high[-1]**2-.25)/AMIN**3
    before = sqrt((early-rad_cap)/(2*j_bound**2))
    after = (sqrt(flux)+sqrt(rad_cap-kinetic))/sqrt(kinetic)
    if not (before > 32 and after < 6.2):
        raise ArithmeticError("Variation test")
    return dict(source_error=discrepancy, x_early=x[i], x_late=x[-1],
                early_density_floor=early, late_density_floor=late,
                delivered_floor=w, amplitude_integral_ceiling=j_bound,
                receiver_time_ceiling=dt.sum(), displacement_ceiling=phi_max,
                infall_floor=infall, speed_floor=speed[-1], exit_time_ceiling=t_exit, tail_time_floor=tail,
                kinetic_floor=kinetic, remaining_flux_ceiling=flux,
                early_peak_floor=before, late_dip_ceiling=after)


def calculate(research):
    prepare = runpy.run_path(str(research/"HDBLAST_PULSE_STORAGE_20261212/field/check.py"))["prepare"]
    cases = {}
    for name in ("center", "half_positive"):
        src, duration, radius, alpha, front, initial = prepare(research, name)
        energy = src.energy
        bs = sqrt(1+radius**2)*exp(alpha)-2*energy/radius**2
        floor = initial-1.5*energy*bs
        g0 = bs/(front["a"]*(1+front["H"]))
        if not (src.fraction == .5 and .978 < energy < .979 and .00831 < duration < .00832
                and 1.842 < g0 < 1.84202 and floor > MU and initial == A0**2
                and -.000046 < front["H"] < -.000045 and 4.69999 < front["a"] <= A0
                and radius == .999*A0 and sqrt(1+1/(4*MU))-1 < CAP):
            raise ArithmeticError("Calibrated parameters changed")
        cases[name] = dict(mu_floor=floor, first_shift=g0,
                           coarse=envelope(src, 2), fine=envelope(src, 4))
    return dict(recoverable_squared=recovery(), radiation_cost=RADIATION,
                radiation_ceiling=RADIATION/AMIN**3,
                early_cut=S0, late_cut=S1, last_time=END, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False)+"\n")

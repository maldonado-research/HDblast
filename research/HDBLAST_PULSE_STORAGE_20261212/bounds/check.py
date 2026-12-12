"""Necessary loading tests in the canonical scalar normalization of HDblast."""
import argparse
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad


def shape(x):
    return x*x*(3-2*x)


def transit_factor(height_fraction, compression=0., exponent=0.):
    """The integral and a conservative partition sum for the shortest possible transit."""
    def integrand(x):
        return 1 / sqrt(1-height_fraction*shape(x)-compression*exp(-exponent*x))
    integral = quad(integrand, 0, 1, epsabs=1e-12, epsrel=1e-12)[0]
    nodes = np.linspace(0., 1., 8193)
    # On [left,right], the two costs are bounded below at opposite endpoints.
    allowance = 1-height_fraction*shape(nodes[:-1])-compression*np.exp(-exponent*nodes[1:])
    lower = float(np.mean(1/np.sqrt(allowance)))
    if not 1 <= lower <= integral <= lower+.003:
        raise ArithmeticError("Transit quadrature comparison failed")
    return dict(partition=lower, quadrature=integral)


def launch_test():
    # The gravitational source mass floor is rounded down for both two-mode preparations.
    mass_floor = 9.39
    a0, width, height, coupling = 4.7, .0012, .01272, 5500.
    cap = sqrt(1+1/(4*mass_floor))-1
    compression = (sqrt(2*mass_floor)/a0)**3
    clock = width/sqrt(2*cap)
    simple = transit_factor(height/cap)
    coupled = transit_factor(height/cap, compression, coupling*width)
    minimum = clock*simple["partition"]
    restricted = clock*coupled["partition"]
    if not (.01410 < minimum < .01411 and .01503 < restricted < .01504):
        raise ArithmeticError("Unexpected crossing-time bounds")
    return dict(assumed_mass_floor=mass_floor, initial_radius=a0, width=width,
                height=height, coupling=coupling, density_cap=cap,
                compression_floor=compression, naive_time=clock,
                cubic_factor=simple, nonnegative_path_factor=coupled,
                crossing_time_floor=minimum, nonnegative_path_time_floor=restricted)


def coupling_screen(fraction, compression, reach):
    """Partition both field and dimensionless coupling to bound the infimum."""
    minimum = log(compression/(1-fraction))
    # D >= minimum from the residual alone. D >= upper gives D*integral >= upper.
    upper = 4*minimum
    nodes = np.linspace(0., 1., 1001)
    base = 1-fraction*shape(nodes[:-1])
    limits = np.linspace(minimum, upper, 501)
    bound = upper
    for low, high in zip(limits, limits[1:]):
        # The kinetic allowance increases with D. Bound it from above on each cell.
        allowance = base-compression*np.exp(-high*nodes[1:])
        if np.min(allowance) <= 0:
            continue
        bound = min(bound, low*float(np.mean(1/np.sqrt(allowance))))
    return bound/reach


def old_target(row, a0):
    total = row["tail"]["scalar"]+row["tail"]["radiation"]
    fraction = row["tail"]["scalar"]/total
    duration = row["loading_span"]
    reach = duration*sqrt(2*total)
    compression = (row["tail"]["a"]/a0)**3
    factor = transit_factor(fraction)
    width_cap = reach/factor["partition"]
    coupling = coupling_screen(fraction, compression, reach)
    return dict(duration=duration, density=total, height_fraction=fraction, compression_floor=compression,
                speed_only_width_cap=reach, cubic_width_cap=width_cap,
                cubic_factor=factor, nonnegative_path_coupling_floor=coupling)


def calculate(research):
    target = research/"HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/scalar/results.json"
    records = json.loads(target.read_bytes())
    controls = {key:old_target(records[key], radius)
                for key, radius in (("compact",2.), ("calibrated",4.7))}
    if not (controls["compact"]["nonnegative_path_coupling_floor"] > 53000 and
            controls["calibrated"]["nonnegative_path_coupling_floor"] > 9200):
        raise ArithmeticError("Old target screens changed")
    return dict(cubic=launch_test(), earlier_targets=controls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False)+"\n")

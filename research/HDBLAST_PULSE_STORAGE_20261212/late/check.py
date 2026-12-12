"""Check a scalar-to-radiation expansion interval from a late numerical state."""
import argparse
import json
from math import isclose, isfinite, log, sqrt
from pathlib import Path


def certificate(a, H, mu, distance, u, B, radiation, gamma, decay, m2, gate_distance):
    """All times and densities use the proper receiver clock and tension units."""
    if not (a > 0 and H > 0 and mu >= 0 and radiation > 0 and B >= 0 and
            min(gamma, decay, m2) > 0 and distance < gate_distance and gate_distance > 0):
        raise ValueError("Invalid post-gate state")
    m = sqrt(m2)
    x = -m*distance
    scalar = .5*(x*x+u*u)
    gate_height = .5*m2*gate_distance**2
    if not scalar < gate_height:
        raise ValueError("Further coupling to the buffer cannot be excluded")
    energy = scalar+B+radiation
    upper_H = sqrt(energy*(2+energy)+mu/a**4)
    exact_H2 = upper_H**2-1/a**2
    constraint_error = abs(H*H-exact_H2)/(2*radiation)
    if exact_H2 <= 0 or constraint_error > 1e-5:
        raise ValueError("Late state does not satisfy the expanding Friedmann constraint")

    # The minimum generalized eigenvalue of the dissipation form is concave in D.
    dmax = gamma+3*upper_H
    c = min(gamma/(2*m), 2*m/dmax, .8)
    def rate(damping):
        return damping-abs(damping-2*c*m)/sqrt(1-c*c)
    raw_k = min(rate(gamma), rate(dmax))
    k = .99999*raw_k
    if k <= 4*upper_H or decay <= upper_H:
        raise ValueError("Late state is too early for the uniform dissipation bound")
    least_determinant = min((1-c*c)*(d-k)**2-(d-2*m*c)**2 for d in (gamma,dmax))
    if not (least_determinant > 0 and 2*c*m > k):
        raise ValueError("Dissipation matrix is not positive definite")

    Sbound = (scalar+c*x*u)/(1-c)
    C = radiation*a**4
    nonrad = (Sbound+B)/radiation
    positive = nonrad+energy*(1+nonrad)/2+mu/(2*C)
    fraction = 1/(1+nonrad)
    curvature = 1/(2*radiation*a*a)
    if not (positive < .01 and curvature < .01):
        raise ValueError("One percent comparison window absent")
    growth = sqrt(.01/curvature)
    K = (energy+4*upper_H*Sbound/(k-4*upper_H)+upper_H*B/(decay-upper_H))*a**4
    lower = sqrt(2*C+mu)
    upper = sqrt(2*K+mu+K*K/lower**4)
    if not (a*growth <= lower <= upper and isfinite(upper)):
        raise ArithmeticError("Inconsistent expansion interval or maximum")
    return dict(a=a, H=H, constraint_scaled_error=constraint_error,
                gate_height=gate_height, scalar=scalar, scalar_upper=Sbound,
                radiation=radiation, buffer_upper=B, upper_H=upper_H,
                lyapunov_c=c, uniform_rate=k, least_determinant=least_determinant,
                lower_radiation_share=fraction, upper_H2_over_2r=1+positive,
                lower_H2_over_2r=.99, curvature_ratio=curvature,
                expansion_factor=growth, additional_efolds=log(growth),
                minimum_later_maximum=lower, maximum_later_maximum=upper)


def check_case(row):
    p = row["parameters"]
    start, end = row["last"], row["late"]
    distance = end["distance"]
    gate_distance = sqrt(2*p["height"]/p["m2"]) - .5*p["shoulder"]
    minimum = gate_distance + p["width"] + p["shoulder"]
    if not (start["H"] > 0 and start["t"] < end["t"] and start["a"] < end["a"]
            and start["B"] > 0 and isclose(minimum-end["phi"],distance,rel_tol=1e-9)
            and isclose(end["V"],.5*p["m2"]*distance**2,rel_tol=1e-9)):
        raise ValueError("Post-gate expansion data are inconsistent")
    log_buffer = (log(start["B"]) + 3*log(start["a"]/end["a"])
                  - p["decay"]*(end["t"] - start["t"]))
    buffer_upper = 1e-300
    if not (log_buffer < -2700 < log(buffer_upper) and 0 <= end["B"] <= buffer_upper):
        raise ValueError("Dust bound failed")
    result = certificate(end["a"],end["H"],row["pulse"]["mu"],distance,end["u"],
                         buffer_upper,end["r"],p["damping"],p["decay"],p["m2"],gate_distance)
    result.update(log_buffer=log_buffer, start_time=end["t"])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary", type=Path, required=True, help="Regenerated field/results.json")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    primary = json.loads(args.primary.read_bytes())
    result = {name:check_case(primary["cases"][name]) for name in ("center","half_positive")}
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")

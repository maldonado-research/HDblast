"""Test the scalar junction constraint on prescribed expanding-shell particle histories."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, simpson


def coefficients(electric, magnetic, incident):
    """Shell-frame normal pressure and inward energy flux in parent normalization."""
    inward = np.einsum("ij,ij->i", incident, incident)
    outgoing = np.sum((electric - incident)**2, axis=1)
    return inward + outgoing - .5*np.sum(magnetic**2, axis=1), inward - outgoing


def background(hist, t):
    keys = ("a", "H", "e", "K", "D", "theta", "u", "X", "B", "incoming", "intrinsic")
    if t[0] < hist["t"][0] or t[-1] > hist["t"][-1]:
        raise ValueError("Particle history extends beyond its parent")
    # Reconstruct nonlinear gas quantities at original fluid knots before sampling.
    theta, u = hist["theta"], hist["u"]
    gamma = np.hypot(1., u)
    enthalpy = 2.5*theta + np.hypot(1., 1.5*theta)
    rest = hist["D"] / hist["a"]**3
    gas = rest * (enthalpy*gamma - theta/gamma)
    internal = rest * (1.5*theta + (2.25*theta**2)/(1.+np.hypot(1.,1.5*theta)))
    gas_again = (rest + hist["intrinsic"]) * gamma + rest * theta * (u**2/gamma)
    if (not np.allclose(gas, gas_again, rtol=2e-12, atol=1e-17)
            or not np.allclose(internal, hist["intrinsic"], rtol=2e-12, atol=1e-17)):
        raise ValueError("Parent gas normalization mismatch")
    bg = {key: np.interp(t, hist["t"], hist[key]) for key in keys}
    bg["gas"] = np.interp(t, hist["t"], gas)
    fluid_pressure = rest*(theta+enthalpy*u**2/3)/gamma
    bg["gas_pressure"] = np.interp(t, hist["t"], fluid_pressure)
    a, h, e = hist["a"], hist["H"], hist["e"]
    mass_rad = h**2 + 1/a**2-e*(2+e)
    normal = hist["incoming"]**2+(hist["X"]-hist["incoming"])**2-.5*hist["B"]**2
    acceleration = np.gradient(h, hist["t"], edge_order=2) + h**2
    pressure = (1-2*e-(acceleration+1+mass_rad+2*normal)/(1+e))/3
    bg["pressure"] = np.interp(t, hist["t"], pressure)
    return bg


def audit(trace, hist):
    t = trace["t"]
    p = background(hist, t)
    a, h, energy = p["a"], p["H"], p["e"]
    if np.any(h <= 0) or not np.allclose(a, trace["a"], rtol=5e-12):
        raise ValueError("Expected the matched expanding branch")
    a4, h2 = a**4, h**2
    parent_mass = a4 * (h2 + 1/a**2 - energy*(2+energy))
    # The fully coupled fluid parent contains one collective axial field.
    n0, flux0 = coefficients(p["X"][:,None], p["B"][:,None], p["incoming"][:,None])
    parent_field = .5*p["K"]*(p["X"]**2+p["B"]**2)
    mass_rate0 = -4*a4*(h*n0+(1+energy)*flux0)
    parent_mass_drift = parent_mass[0]+cumulative_trapezoid(mass_rate0, t, initial=0)-parent_mass
    if np.max(abs(parent_mass_drift / (h2*a4))) > .001:
        raise ValueError("Fluid-only mass reconstruction differs from the supplied expansion")
    out = {}
    residuals = {}
    mode_scale = .04/np.sqrt(2.)
    reference_b = np.column_stack([mode_scale*np.interp(t, hist["t"],hist[name]) for name in ("B1","B2")]
                                  + [p["B"]])
    for mode, field, magnetic, incident, gas, gas_pressure, gas_rest in (
        ("fluid_with_transverse_tests", trace["E_reference"], reference_b, trace["I_original"],
         p["gas"], p["gas_pressure"], p["D"]/a**3),
        ("fixed_inflow", trace["E_open"], trace["B_open"], trace["I_original"],
         trace["rho_open"]+trace["rest_density"], trace["gas_pressure_open"], trace["rest_density"]),
        ("with_return", trace["E"], trace["B"], trace["I_original"]+trace["delta_I"],
         trace["rho"]+trace["rest_density"], trace["gas_pressure"], trace["rest_density"]),
    ):
        field_energy = .5*p["K"]*np.sum(field**2 + magnetic**2, axis=1)
        delta_gas, delta_field = gas-p["gas"], field_energy-parent_field
        delta = delta_gas + delta_field
        normal, flux = coefficients(field, magnetic, incident)
        density_term = delta*(2+2*energy+delta)
        # Match a,H at the first knot, including the small transverse field energy.
        initial_mass_correction = -a4[0]*density_term[0]
        pressure_rate = -4*a4*h*(normal-n0)
        flux_rate = -4*a4*((flux-flux0)*(1+energy) + flux*delta)
        mass_rate = pressure_rate + flux_rate
        change = initial_mass_correction + cumulative_trapezoid(mass_rate, t, initial=0)
        residual = (density_term + change/a4)/h2
        end_quad = initial_mass_correction + simpson(mass_rate, x=t)
        if residual[0] != 0 and abs(residual[0]) > 2e-14:
            raise ValueError("Initial constraint matching failed")
        # Independently integrate the absolute mass law and subtract the corresponding
        # fully reconstructed fluid constraint. This avoids using the expanded differences.
        new_energy = energy + delta
        rate = -4*a4*(normal*h+(1+new_energy)*flux)
        new_mass = parent_mass[0] + initial_mass_correction + cumulative_trapezoid(rate,t,initial=0)
        absolute_defect = (new_energy*(2+new_energy) + new_mass/a4 - 1/a**2 - h2)/h2
        fluid_defect = parent_mass_drift/(h2*a4)
        if not np.allclose(absolute_defect-fluid_defect, residual, atol=1e-12,rtol=1e-10):
            raise ValueError("Absolute and differential mass calculations disagree")
        # An independent route eliminates the bulk flux using shell matter conservation.
        # Each massive track satisfies 0 <= rho - tr(P) <= its rest weight / volume.
        # Compare the measured scalar pressure with this interval and the mass-flux route.
        p_low = (gas-gas_rest)/3 - p["gas_pressure"] + delta_field/3
        p_high = p_low + gas_rest/3
        p_meas = gas_pressure - p["gas_pressure"] + delta_field/3
        if np.any(p_meas < p_low-1e-12) or np.any(p_meas > p_high+1e-12):
            raise ValueError("Pressure outside massive particle trace bounds")
        coeff = 2*a4*h
        common = delta*(1-2*energy-delta-3*p["pressure"]) - 2*(normal-n0)
        alt = [cumulative_trapezoid(coeff*(common-3*(1+new_energy)*dp), t, initial=0)/(a4*h2)
               for dp in (p_high, p_low, p_meas)]
        pressure_discrepancy = np.maximum(0., np.maximum(alt[0]-residual, residual-alt[1]))
        peak = int(np.argmax(abs(residual)))
        out[mode] = dict(
            initial_delta_mass=initial_mass_correction,
            gas_density_change_final=float(delta_gas[-1]),
            field_density_change_final=float(delta_field[-1]),
            delta_matter_term_over_H2_final=float(density_term[-1]/h2[-1]),
            delta_mass_term_over_H2_final=float(change[-1]/(a4[-1]*h2[-1])),
            integrated_pressure_contribution_final=float(np.trapezoid(pressure_rate,t)),
            integrated_flux_contribution_final=float(np.trapezoid(flux_rate,t)),
            fractional_H2_residual_final=float(residual[-1]),
            fractional_H2_residual_at_abs_peak=float(residual[peak]),
            peak_age=float(t[peak]-t[0]),
            pressure_route_final_range=[float(bound[-1]) for bound in alt[:2]],
            pressure_route_measured_final=float(alt[2][-1]),
            pressure_route_measured_peak_difference=float(np.max(abs(alt[2]-residual))),
            pressure_route_max_absolute_disagreement=float(np.max(pressure_discrepancy)),
            end_same_initial_mass_residual=float(residual[-1]-initial_mass_correction/(a4[-1]*h2[-1])),
            end_quadrature_shift_over_H2=float((end_quad-change[-1])/(a4[-1]*h2[-1])),
        )
        out[mode]["profile"] = [[float(t[i]-t[0]),float(residual[i])] for i in np.linspace(0,len(t)-1,65,dtype=int)]
        residuals[mode] = residual
    difference = residuals["with_return"]-residuals["fixed_inflow"]
    out["return_minus_fixed_final"] = float(difference[-1])
    out["return_minus_fixed_absolute_peak"] = float(np.max(abs(difference)))
    out["return_minus_passive_fluid_final"] = float((residuals["with_return"]-residuals["fluid_with_transverse_tests"])[-1])
    parent_rate_norm = parent_mass_drift / (a4*h2)
    out["parent_reconstruction_max_absolute_H2_fraction"] = float(np.max(abs(parent_rate_norm)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--histories", type=Path, required=True)
    ap.add_argument("--traces", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    result = {}
    for trace in sorted(args.traces.glob("a*.npz")):
        label = trace.stem.split("-")[0]
        with np.load(trace, allow_pickle=False) as data, np.load(args.histories / (label+".npz"), allow_pickle=False) as h:
            result[trace.stem] = audit(dict(data), dict(h))
    if not result:
        raise ValueError("No kinetic traces found")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

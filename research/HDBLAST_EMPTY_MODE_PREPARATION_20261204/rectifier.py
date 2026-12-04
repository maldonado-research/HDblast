"""Can a closed donor transfer launch energy to an empty slow mode before release?

All three modes are co-located at fixed radius. Time t is proper time on the
emitter. The first donor with frequency Omega interacts with the slow mode of
frequency w. The second donor with frequency 4 Omega is free. One mirror copy
carries initial energy U0 per comoving solid angle, with the #216 signed
displacements (cos(theta), sin(theta)) in energy quadratures and zero velocities.

For unit canonical masses set X*=sqrt(2 U0)/Omega, s=Omega*t, x=X/X*, y=Y/X*,
e=epsilon/X*, r=w/Omega, k=g/Omega**2=eta*r. Primes below denote s derivatives.
The three energies in units of U0 are
  x'**2+x**2, y'**2+r**2*y**2, sin(theta)**2,
and the interaction energy is -2*k*y*f(x). We set f(x)=sqrt(x*x+e*e)-e for
the smooth even coupling; the sign-preserving control uses f(x)=x. Since
|f(x)|<=|x| and eta<1, completing the square in y gives a nonnegative potential
bounded below by (1-eta**2)*x**2. The smooth sign-insensitive force on the
receiver rectifies repeated positive and negative donor oscillations.

The static coordinate-spring control has the independent invariant
J=(q.T q+p.T K^-1 p)/2 for positive constant stiffness K. It bounds the bare
receiver energy by w**2*J. With the actual at-rest preparation this gives
sum_j E_j*(w/Omega_j)**2, even if both donors couple to the receiver.
At a donor displacement zero the interaction vanishes and instantaneous
decoupling changes the Hamiltonian by exactly zero. The experiment assumes a
latch at the sixth zero, closed radiation ports and a frozen geometry during
preparation. Co-location, latch mechanics, opening the original emitting port,
propagation, damping and full 5D backreaction remain to be modeled. An empty
receiver acquiring the reference energy does not imply the phase of a previous
late trigger. After decoupling, high and slow quadratures are propagated freely;
waiting for a slow turning point generally does not reset the donor phase.
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

OMEGA = 1511.7043847258083
W = 4.
U0 = .9781151496823585
ANGLES = {"center": .01452122900046797, "half_positive": .09640482586421788}
R = W/OMEGA
ETA = .96
LOWER_ETA = .90
EPS = .05
REFERENCE_ENERGY = .0006
SWITCH_NODE = 6
NODE_BRACKET_HALF_WIDTH = 1e-7  # Dimensionless donor-clock interval.
SAMPLE_COUNT = 2049


def coupling_ratio(kind):
    return LOWER_ETA if kind == "smooth_even_lower_coupling" else ETA


def shape(x, kind):
    if kind == "odd_linear":
        return x, 1.
    length = np.hypot(x, EPS)
    return x*x/(length+EPS), x/length


def integrate(c1, kind, refined=False):
    k = coupling_ratio(kind)*R
    def rhs(s, z):
        x, y, px, py, *_ = z
        f, derivative = shape(x, kind)
        high_force = k*y*derivative
        low_force = k*f
        # The two signed work integrals reconstruct both bare energies.
        return px, py, -x+high_force, -R*R*y+low_force, 2*px*high_force, 2*py*low_force

    def zero(s, z):
        return z[0]

    zero.direction = 0
    # Continue a short distance past the sixth zero to compare common fixed times.
    solution = solve_ivp(rhs, (0., 6*math.pi), [c1, 0., 0., 0., 0., 0.],
                         method="DOP853", rtol=3e-13 if refined else 2e-11,
                         atol=1e-15 if refined else 2e-14, max_step=.025 if refined else .08,
                         events=zero, dense_output=True)
    if not solution.success or len(solution.t_events[0]) != SWITCH_NODE:
        raise ArithmeticError("Missing donor zero crossing or failed integration")
    return solution


def material_state(z, c2, kind):
    x,y,px,py,work_x,work_y = map(float, z)
    f, _ = shape(x,kind)
    high = U0*(x*x+px*px)
    slow = U0*((R*y)**2+py*py)
    interaction = -2*U0*(coupling_ratio(kind)*R)*y*f
    return dict(high1_energy=high,high2_energy=U0*c2*c2,slow_energy=slow,
                slow_energy_over_reference=slow/REFERENCE_ENERGY,
                interaction_energy=interaction,work_to_disconnect=-interaction,
                high1_signed_work=U0*work_x,slow_signed_work=U0*work_y,
                high1_displacement_quadrature=x,high1_momentum_quadrature=px,
                slow_displacement_quadrature=R*y,slow_momentum_quadrature=py,
                slow_phase_radians=math.atan2(py,R*y))


def exact_linear(c1, s):
    k = ETA*R
    kappa = np.array([[1.,-k],[-k,R**2]])
    eigenvalues, rotation = np.linalg.eigh(kappa)
    frequencies = np.sqrt(eigenvalues)
    amplitudes = rotation.T @ [c1,0.]
    return np.r_[rotation@(amplitudes*np.cos(frequencies*s)),
                 rotation@(-amplitudes*frequencies*np.sin(frequencies*s))]


def analyze(theta, kind, common_time):
    c1,c2 = math.cos(theta),math.sin(theta)
    eta = coupling_ratio(kind)
    k = eta*R
    coarse, fine = (integrate(c1,kind,flag) for flag in (False,True))
    s = float(fine.t_events[0][SWITCH_NODE-1])
    bracket = np.array([s-NODE_BRACKET_HALF_WIDTH,s+NODE_BRACKET_HALF_WIDTH])
    crossing_x = fine.sol(bracket)[0]
    if not crossing_x[0] < 0 < crossing_x[1]:
        raise ArithmeticError("Missing sign bracket")
    z = fine.sol(s)
    event = material_state(z,c2,kind)
    old = material_state(coarse.sol(coarse.t_events[0][SWITCH_NODE-1]),c2,kind)
    x,y,px,py,wx,wy = fine.y
    fixed_samples = fine.sol(np.linspace(0.,s,SAMPLE_COUNT))
    sampled_slow = fixed_samples[3]**2+(R*fixed_samples[1])**2
    f,_ = shape(x,kind)
    slow = py**2+(R*y)**2
    high = px**2+x**2
    potential = x*x+(R*y)**2-2*k*y*f
    # Analytic lower bound with the square completed; the (1-eta^2)*x^2 remainder is positive.
    if (not 0 < eta < 1 or np.min(potential-(1-eta**2)*x*x) < -1.e-13
            or not math.isclose(U0*(c1*c1+c2*c2),U0,rel_tol=2e-15)):
        raise ArithmeticError("Inconsistent launch normalization or potential positivity")
    if abs(event["high1_signed_work"]+event["slow_signed_work"])>2e-10:
        raise ArithmeticError("The disconnected bare-mode energies fail the donor debit")
    total_err = np.max(abs(slow+high+c2*c2-2*k*y*f-1))
    high_err = np.max(abs(high-c1*c1-wx))
    slow_err = np.max(abs(slow-wy))
    errors = dict(total_energy_relative=float(total_err),high_work_absolute=U0*float(high_err),
                  slow_work_absolute=U0*float(slow_err),
                  refinement_energy_abs=abs(event["slow_energy"]-old["slow_energy"]),
                  refinement_event_time=abs(s-coarse.t_events[0][SWITCH_NODE-1])/OMEGA)
    if kind=="odd_linear":
        points=np.linspace(0,6*math.pi,41)
        errors["exact_normal_mode_max_abs"]=float(max(np.max(abs(exact_linear(c1,t)-fine.sol(t)[:4]))
                                                     for t in points))
    if max(errors.values())>3e-10 or abs(event["work_to_disconnect"])>1e-13:
        raise ArithmeticError("Energy, signed work, node or refinement check failed")
    # First future turning point with positive slow displacement at rest.
    wait=(event["slow_phase_radians"]%(2*math.pi))/W
    extra_s=OMEGA*wait
    source_at_rest_time=[
        z[0]*math.cos(extra_s)+z[2]*math.sin(extra_s),
        z[2]*math.cos(extra_s)-z[0]*math.sin(extra_s),
        c2*math.cos(4*(s+extra_s)),-c2*math.sin(4*(s+extra_s))]
    linear_limit=U0*(c1*c1*R**2+c2*c2*(R/4)**2)
    out = dict(coupling_over_Omega_omega=eta,linear_energy_ceiling_both_original_donors=linear_limit,
               initial_mode_energies=[U0*c1*c1,U0*c2*c2,0.],
               energy_quadrature_convention="frequency times displacement and signed velocity, divided by sqrt(2 U0)",
               zero_times_proper=(fine.t_events[0]/OMEGA).tolist(),sixth_time_bracket=(bracket/OMEGA).tolist(),
               sixth_zero_proper_time=s/OMEGA,sixth_zero=event,
               wait_to_positive_slow_turn_after_disconnect=wait,
               high1_high2_quadratures_at_slow_turn=source_at_rest_time,
               high2_quadratures_at_switch=[c2*math.cos(4*s),-c2*math.sin(4*s)],
               sampled_max_slow_energy_through_sixth_zero=float(U0*sampled_slow.max()),
               checks=errors)
    for name,time in (("fixed_center_switch_clock",common_time),("fixed_nonnode_clock",5*math.pi/OMEGA)):
        out[name] = dict(time=time,**material_state(fine.sol(time*OMEGA),c2,kind))
    return out


def calculate():
    center = integrate(math.cos(ANGLES["center"]),"smooth_even",True)
    common_time = center.t_events[0][SWITCH_NODE-1]/OMEGA
    results = {kind:{name:analyze(angle,kind,common_time) for name,angle in ANGLES.items()}
               for kind in ("smooth_even","odd_linear","smooth_even_lower_coupling")}
    if not all(x["sixth_zero"]["slow_energy"]>REFERENCE_ENERGY for x in results["smooth_even"].values()):
        raise ArithmeticError("Common rectifier failed the registered energy comparison")
    if not all(x["sixth_zero"]["slow_energy"]<REFERENCE_ENERGY for x in results["smooth_even_lower_coupling"].values()):
        raise ArithmeticError("Lower-coupling sensitivity changed class at sixth zero")
    if not all(x["sampled_max_slow_energy_through_sixth_zero"] < x["linear_energy_ceiling_both_original_donors"] for x in results["odd_linear"].values()):
        raise ArithmeticError("Linear control failed the analytic bound")
    xunit=math.sqrt(2*U0)/OMEGA
    return dict(omega_high1=OMEGA,omega_high2=4*OMEGA,omega_slow=W,initial_energy_per_copy=U0,
                preparation_angles=ANGLES,epsilon_physical=EPS*xunit,displacement_unit=xunit,
                epsilon_over_displacement_unit=EPS,coupling_g=ETA*OMEGA*W,coupling_over_Omega_omega=ETA,
                energy_comparison=REFERENCE_ENERGY,
                sampled_energy_grid_points_through_node=SAMPLE_COUNT,
                sixth_node_bracket_dimensionless_half_width=NODE_BRACKET_HALF_WIDTH,
                results=results)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description="Run the closed-port preparation and signed-force controls.")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(calculate(),sort_keys=True,indent=2,allow_nan=False)+"\n")

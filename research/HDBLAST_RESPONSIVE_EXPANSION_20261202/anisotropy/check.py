"""Quantify the local quadratic brane-stress terms omitted by the scalar model."""
import argparse
import json
from pathlib import Path

import numpy as np


def cyclic_average(vector, matrix):
    """Sum three cyclic orientations with equal energy, preserving collective normalization."""
    vector_sum = np.zeros(3)
    matrix_sum = np.zeros((3,3))
    for n in range(3):
        vector_sum += np.roll(vector, n)
        matrix_sum += np.roll(matrix, (n,n), axis=(0,1))
    return vector_sum / 3, matrix_sum / 3


def quadratic_source(energy, flux, pressure):
    """Shiromizu-Maeda-Sasaki local S_mu,nu, using covariant T in signature (-,+,+,+)."""
    metric = np.diag([-1.,1.,1.,1.])
    tensor = np.empty((4,4))
    tensor[0,0] = energy
    tensor[0,1:] = tensor[1:,0] = -flux
    tensor[1:,1:] = pressure
    mixed = metric @ tensor
    trace = np.trace(mixed)
    contraction = np.trace(mixed @ mixed)
    return (trace*tensor/12 - tensor@metric@tensor/4
            + (contraction/8-trace**2/24)*metric)


def roll_bounds(stress, flux):
    """Bounds for a common roll around the representative stream's primary z axis."""
    second_harmonic = np.hypot(stress[0, 1], (stress[0, 0] - stress[1, 1]) / 2)
    first_harmonic = np.sqrt(2.) * np.hypot(stress[0, 2], stress[1, 2])
    h2_bound = (second_harmonic + first_harmonic)**2
    acceleration_max = (abs(flux[2]) + np.sqrt(2.) * np.hypot(flux[0], flux[1]))**2
    return h2_bound, acceleration_max


def rotation_check():
    """Test the contractions in a frame with nonzero q and anisotropic stresses."""
    rng = np.random.default_rng(737)
    max_energy_error = 0.
    max_acc_error = 0.
    for i in range(40):
        raw = rng.standard_normal((9,3))
        lorentz = np.sqrt(1 + np.sum(raw**2, axis=1))
        # Include an ensemble in a moving frame via a Lorentz boost of the particle tensor.
        four = np.column_stack((lorentz,raw))
        tensor = (four.T/lorentz)@four/len(raw)
        speed = .12 + .75*i/39
        direction = np.array([.2,-.9,.3])
        direction /= np.linalg.norm(direction)
        gamma = 1 / np.sqrt(1-speed**2)
        boost = np.eye(4)
        boost[0,0] = gamma
        boost[0,1:] = boost[1:,0] = gamma*speed*direction
        boost[1:,1:] += (gamma-1)*np.outer(direction, direction)
        boosted = boost@tensor@boost.T
        energy = boosted[0,0]
        raw_flux, raw_stress = boosted[0, 1:], boosted[1:, 1:]
        h2_bound, acc_bound = roll_bounds(raw_stress, raw_flux)
        for angle in np.arange(64) * (2 * np.pi / 64):
            c, s = np.cos(angle), np.sin(angle)
            rotation = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
            rotated_flux, rotated_stress = cyclic_average(rotation @ raw_flux,
                                                          rotation @ raw_stress @ rotation.T)
            pi = rotated_stress - np.eye(3) * np.trace(rotated_stress) / 3
            if (1.5 * np.sum(pi**2) > h2_bound * (1+2e-13)
                    or 3 * np.dot(rotated_flux, rotated_flux) > acc_bound * (1+2e-13)):
                raise ValueError("Angular bound excludes a directly rotated test tensor")
        flux, spatial = cyclic_average(raw_flux, raw_stress)
        pressure = np.trace(spatial)/3
        local = quadratic_source(energy, flux, spatial)
        ideal = quadratic_source(energy, np.zeros(3), pressure*np.eye(3))
        delta_h2 = 12*(local[0,0]-ideal[0,0])
        delta_acc = -6*(local[0,0]-ideal[0,0]+np.trace(local[1:,1:]-ideal[1:,1:]))
        pi = spatial-pressure*np.eye(3)
        max_energy_error = max(max_energy_error, abs(delta_h2+1.5*np.sum(pi**2))/energy**2)
        max_acc_error = max(max_acc_error, abs(delta_acc-3*np.dot(flux,flux))/energy**2)
    if max(max_energy_error,max_acc_error)>2e-13:
        raise ValueError("Independent covariant stress contractions disagree")
    return dict(kinetic_ensembles=40, explicit_rolls_per_ensemble=64, verified_covariant_source=True)


def evaluate(item):
    gas = np.array(item["Pgas"], dtype=float)
    qgas = np.array(item["qgas"], dtype=float)
    electric = np.array(item["E"], dtype=float)
    magnetic = np.array(item["B"], dtype=float)
    k, h = item["K"], item["H"]
    if (gas.shape!=(3,3) or any(v.shape!=(3,) for v in (qgas,electric,magnetic))
            or not np.isfinite([*gas.flat,*qgas,*electric,*magnetic,k,h]).all()
            or h==0 or k<=0 or not np.allclose(gas,gas.T,atol=1e-15,rtol=1e-12)):
        raise ValueError("Expected a symmetric particle stress, vector fields and nonzero H")
    field_energy = k*(electric@electric+magnetic@magnetic)/2
    field = field_energy*np.eye(3)-k*(np.outer(electric,electric)+np.outer(magnetic,magnetic))
    poynting = k*np.cross(electric,magnetic)
    spatial, flux = gas+field, qgas+poynting
    q, stress = cyclic_average(flux,spatial)
    tracefree = stress-np.eye(3)*np.trace(stress)/3
    tracefree_sq = np.sum(tracefree**2)
    sumoff = spatial[0,1]+spatial[1,2]+spatial[2,0]
    energy_shift = -1.5*tracefree_sq
    acc_shift = 3*(q@q)
    if not (np.isclose(energy_shift,-sumoff**2,rtol=2e-12,atol=1e-32)
            and np.isclose(acc_shift,flux.sum()**2,rtol=2e-12,atol=1e-32)):
        raise ValueError("Explicit cyclic average differs from the tensor identities")
    # Allow a common roll of every charged species and its field about its primary axis.
    all_rolls_energy, all_rolls_acc = roll_bounds(spatial, flux)
    if abs(energy_shift)>all_rolls_energy*(1+2e-13) or acc_shift>all_rolls_acc*(1+2e-13):
        raise ValueError("Angular envelopes exclude the measured orientation")
    return dict(H=h, cyclic_offdiagonal_gas=(gas[0,1]+gas[1,2]+gas[2,0])/3,
                cyclic_offdiagonal_field=(field[0,1]+field[1,2]+field[2,0])/3,
                cyclic_energy_flux=q.tolist(), cyclic_pi_squared=tracefree_sq,
                local_H2_term_over_H2=energy_shift/h**2,
                local_acceleration_term_over_H2=acc_shift/h**2,
                common_roll_abs_H2_term_over_H2_upper=all_rolls_energy/h**2,
                common_roll_acceleration_term_over_H2_max=all_rolls_acc/h**2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    source=json.loads(args.input.read_bytes())
    # angular_input is the live solver's endpoint record with proper wall-frame units.
    rows = []
    for row in source["rows"]:
        record = {key: row[key] for key in ("history", "control", "log2_pairs", "steps", "seed", "age")}
        record["correction"] = evaluate(row["angular_input"])
        rows.append(record)
    if not rows:
        raise ValueError("No angular input records")
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(dict(verification=rotation_check(),rows=rows),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()

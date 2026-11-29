"""Partial waves of a dedicated massive vector coupled to one Dirac species."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import eval_jacobi, eval_legendre, roots_legendre

MASS_RATIO = 8300.0
m = 1.0 / MASS_RATIO
WIDTH = 0.035
G2 = 12 * np.pi * WIDTH
I = np.eye(2)
O = np.zeros((2, 2))
SIGMA = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
G0 = np.diag([1, 1, -1, -1])
G = np.array([G0] + [np.block([[O, a], [-a, O]]) for a in SIGMA])
METRIC = np.array([1, -1, -1, -1])
# Incoming/outgoing basis (++,+-,-+,--), in particle helicities in their own directions.
LAMBDA = np.array([0, 1, -1, 0])


def spinor(e, pz, anti, pauli):
    large = np.sqrt(e + m) * pauli
    small = pz * SIGMA[2] @ pauli / np.sqrt(e + m)
    return np.vstack((small, large) if anti else (large, small))


def current(left, right):
    return (left.conj().T @ G0) @ G @ right


def numerators(x, z):
    e = x / 2
    p = np.sqrt((e - m) * (e + m))
    u1 = spinor(e, p, False, I)
    # The negative-energy spinor has the conjugate physical spin label.
    v2 = spinor(e, -p, True, I)
    u2 = spinor(e, -p, False, I[:, ::-1])
    c, h = np.sqrt((1 + z) / 2), np.sqrt((1 - z) / 2)
    r = np.array([[c, -h], [h, c]])
    rotation = np.kron(I, r)
    u3, v4, u4 = (rotation @ a for a in (u1, v2, u2))
    result = [
        np.einsum('mbi,mod,m->odib', current(v2,u1), current(u3,v4), METRIC),
        np.einsum('moi,mbd,m->odib', current(u3,u1), current(v2,v4), METRIC),
        np.einsum('moi,mdb,m->odib', current(u3,u1), current(u4,u2), METRIC),
        np.einsum('mdi,mob,m->odib', current(u4,u1), current(u3,u2), METRIC),
    ]
    return np.real_if_close(np.array(result).reshape(4, 4, 4))


def angular_numerators(x, z):
    # The outgoing spinors enter bilinearly in a common half-angle rotation.
    # Every numerator is therefore a linear combination of 1, cos(theta), sin(theta).
    forward, backward, central = (numerators(x, y) for y in (1., -1., 0.))
    const = (forward + backward) / 2
    slope = (forward - backward) / 2
    return (const + slope * z[:, None,None,None]
            + (central - const) * np.sqrt((1-z)*(1+z))[:, None,None,None])


def wigner(j, incoming, outgoing, z):
    if max(abs(incoming), abs(outgoing)) > j:
        return np.zeros_like(z)
    if incoming == outgoing == 0:
        return eval_legendre(j, z)
    if incoming * outgoing == 1:
        return (1 + z) * eval_jacobi(j-1, 0, 2, z) / 2
    if incoming * outgoing == -1:
        return (1 - z) * eval_jacobi(j-1, 2, 0, z) / 2
    derivative = (j+1) * eval_jacobi(j-1, 1, 1, z) / 2
    return (outgoing-incoming) * np.sqrt((1-z)*(1+z)) * derivative / np.sqrt(j*(j+1))


class Projection:
    def __init__(self, n, jmax):
        # Composite Gauss-Legendre rules resolve both crossed propagators up through x=72.
        edges = np.array([-1, -.9999, -.999, -.99, -.9, -.5, 0, .5, .9, .99, .999, .9999, 1])
        u, w = roots_legendre(n)
        self.z = np.concatenate([(a+b+(b-a)*u)/2 for a, b in zip(edges[:-1], edges[1:])])
        weight = np.concatenate([(b-a)*w/2 for a,b in zip(edges[:-1], edges[1:])])
        self.kernel = np.stack([np.stack([
            np.stack([wigner(j, inc, out, self.z)*weight for inc in LAMBDA]) for out in LAMBDA
        ]) for j in range(jmax+1)])

    def matrices(self, x):
        s = x*x
        beta = np.sqrt(1 - 4*m*m/s)
        coeff = beta * G2 / (32*np.pi)
        z = self.z
        ns, nt, lt, lu = np.moveaxis(angular_numerators(x,z), 1, 0)
        den_s = s-1 + 1j*WIDTH*(s+2*m*m)*beta
        den_t = -1 - (s-4*m*m)*(1-z)/2
        den_u = -1 - (s-4*m*m)*(1+z)/2
        project = lambda matrix: coeff * np.einsum('joiz,zoi->joi', self.kernel, matrix)
        pole = project(ns / den_s)
        crossed = project(-nt / den_t[:,None,None])
        # Full ordered-helicity space with half the phase space for identical particles.
        like = project((lt / den_t[:,None,None] - lu / den_u[:,None,None])/2)
        return pole, crossed, like


def hermitian_real(a):
    return (a + a.swapaxes(-1,-2).conj())/2


def score(a):
    return np.linalg.eigvalsh(hermitian_real(a))


def pole_eigenvalue(x):
    s = x*x
    y = WIDTH*(s+2*m*m)*np.sqrt(1-4*m*m/s)
    return -y / (s-1+1j*y)


def analytic_j0(x):
    s = x*x
    r = s-4*m*m
    # Equal-helicity diagonal, written as positive moment integrals.
    u, w = roots_legendre(32)
    if r < 0.01:
        h, b = np.sum(w/(1+r*(1+u)/2))/2, np.sum(w*(1+u)/(1+r*(1+u)/2))/4
    else:
        h = np.log1p(r)/r
        b = (1-h)/r
    return np.sqrt(r/s)*G2/(16*np.pi)*((2*s-4*m*m)*h-4*m*m*b)


def spin_sums(x,z):
    s = x*x
    t = -(s-4*m*m)*(1-z)/2
    u = -(s-4*m*m)*(1+z)/2
    y = WIDTH*(s+2*m*m)*np.sqrt(1-4*m*m/s)
    ds, dt, du = 1/(s-1+1j*y), 1/(t-1), 1/(u-1)
    def invariants(a,b,c):
        return (2*((b-2*m*m)**2+(c-2*m*m)**2+4*m*m*a),
                2*((a-2*m*m)**2+(c-2*m*m)**2+4*m*m*b),
                4*(c*c-8*m*m*c+12*m**4))
    a,b,c = invariants(s,t,u)
    d,e,f = invariants(t,u,s)
    targets = np.array([a*abs(ds)**2+b*dt**2+c*ds.real*dt,d*dt**2+e*du**2+f*dt*du])
    ns,nt,lt,lu = numerators(x,z)
    measured = np.sum(abs(np.stack([ds*ns-dt*nt,dt*lt-du*lu]))**2,axis=(1,2))/4
    return np.max(abs(measured/targets-1))


def exchange_envelope_on_interval(xmax):
    # Upper bound uniform over pair energies in [2m,xmax] for all integer J.
    low_end = min(1.,xmax)
    low = low_end**2 + m*low_end - 2*m*m
    high = ((1-m)/(1-2*m))*np.log1p(xmax**2-4*m*m) if xmax>=1 else 0.
    return (G2/(8*np.pi))*max(low,high)


def validate(pr):
    errors = dict(angular_interpolation=0., spin_sum_relative=0., numerator_row_identity=0.,
                  numerator_exchange=0., pole_amplitude=0., outside_j1_pole=0.,
                  reciprocity=0., j0_identity=0., quadrature_refinement=0.)
    fine = Projection(32, len(pr.kernel)-1)
    for x in (2.0002*m, .01,.75,.9786,.98296,1.,1.0179,1.4,10.,71.8311):
        for z in (-.95,-.22,.12,.78):
            direct = numerators(x,z)
            interp = angular_numerators(x,np.array([z]))[0]
            errors['angular_interpolation'] = max(errors['angular_interpolation'], float(np.max(abs(direct-interp)))/x**2)
            errors['spin_sum_relative'] = max(errors['spin_sum_relative'],spin_sums(x,z))
            # Equal-helicity t diagonal and complementary opposite-helicity diagonal.
            ae = 2*x*x-6*m*m+2*m*m*z
            ao = (x*x-2*m*m)*(1+z)
            flip = m*x*np.sqrt((1-z)*(1+z))
            double = 2*m*m*(1-z)
            absolute = np.array([[ae,flip,flip,double],[flip,ao,double,flip],
                                 [flip,double,ao,flip],[double,flip,flip,ae]])
            for numerator in direct[[1,2]]:
                errors['numerator_row_identity'] = max(errors['numerator_row_identity'],
                    float(np.max(abs(abs(numerator)-absolute)))/x**2)
            # Reflection and interchange of the outgoing particle labels maps u to t.
            exchanged = numerators(x,-z)[2].reshape(2,2,4).swapaxes(0,1).reshape(4,4)
            errors['numerator_exchange'] = max(errors['numerator_exchange'],
                float(np.max(abs(abs(direct[3])-abs(exchanged))))/x**2)
        results = pr.matrices(x)
        refined = fine.matrices(x)
        pole,extra,like = results
        for a, a_fine in zip(results,refined):
            errors['reciprocity'] = max(errors['reciprocity'],float(np.max(abs(a-a.swapaxes(-1,-2)))))
            errors['quadrature_refinement'] = max(errors['quadrature_refinement'],float(np.max(abs(a-a_fine))))
        expected = pole_eigenvalue(x)
        residual = pole[1] / expected
        errors['pole_amplitude'] = max(errors['pole_amplitude'],abs(pole[1].trace()-expected),
                                      np.max(abs(residual@residual-residual)),np.max(abs(np.imag(residual))))
        errors['outside_j1_pole'] = max(errors['outside_j1_pole'],float(np.max(abs(pole[[0,*range(2,len(pole))]]))))
        errors['j0_identity'] = max(errors['j0_identity'],abs(extra[0,0,0]-analytic_j0(x)),
                                    abs(like[0,0,0]+analytic_j0(x)))
    if max(errors.values()) > 2.e-11:
        raise ArithmeticError(errors)
    return errors


def limits(projection):
    def largest(x):
        pole, extra, _ = projection.matrices(x)
        return score(pole+extra)[1,-1]
    left = brentq(lambda x: largest(x)-.5,.97,.983,xtol=1.e-14)
    right = brentq(lambda x: largest(x)-.5,.983,.995,xtol=1.e-14)
    def derivative(x):
        h = 1.e-5
        return (largest(x-2*h)-8*largest(x-h)+8*largest(x+h)-largest(x+2*h))/(12*h)
    peak = brentq(derivative,.98,.985,xtol=1.e-14)
    pole,extra,_ = projection.matrices(peak)
    a = (pole+extra)[1]
    _, vectors = np.linalg.eigh(hermitian_real(a))
    v = vectors[:,-1]
    ray = np.vdot(v,a@v)
    distance = abs(ray-.5j)-.5
    return dict(lower=left,upper=right,peak=peak,peak_real=ray.real,peak_imaginary=ray.imag,
                min_absolute_correction_at_peak=distance,min_fractional_correction_at_peak=distance/abs(ray))


def summary():
    pr = Projection(24, 12)
    edges = limits(pr)
    ceiling = 71.8311
    energies = np.unique(np.r_[np.geomspace(2*m*(1+1.e-7),ceiling,90),np.linspace(.945,1.055,111),
                                [.97,.983,1.,1.5,2.,8.,40.,ceiling,edges['peak']]])
    scans = []
    for x in energies:
        pole,extra,like = pr.matrices(x)
        unlike_values,like_values = score(pole+extra),score(like)
        scans.append([float(x),float(np.max(unlike_values[1])),float(np.min(unlike_values[1])),
                      float(np.max(abs(unlike_values[[0,*range(2,13)]]))),float(np.max(abs(like_values)))])
    all_outside = max(max(row[3:]) for row in scans)
    bound = exchange_envelope_on_interval(ceiling)
    if all_outside>bound:
        raise ArithmeticError('The numerical projection exceeded the analytic envelope.')
    return dict(width=WIDTH,mass_ratio=MASS_RATIO,old_snapshot_conservative_ceiling=ceiling,
                max_angular_momentum_sampled=12,gauss_nodes_per_panel=24,checks=validate(pr),
                unlike_j1_real_limit_band=edges,uniform_exchange_all_J_bound=bound,
                largest_ceiling_certified_by_exchange_bound=brentq(
                    lambda x:exchange_envelope_on_interval(x)-.5,110.,120.),
                largest_sampled_abs_real_part_excluding_unlike_j1=all_outside,
                scan_columns=['sqrt_s_over_M','unlike_J1_largest_real','unlike_J1_smallest_real',
                              'unlike_J_ne_1_max_abs_real','like_all_sampled_J_max_abs_real'],scan=scans)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path,required=True)
    args = cli.parse_args()
    args.output.write_text(json.dumps(summary(),allow_nan=False,sort_keys=True,indent=2)+'\n')

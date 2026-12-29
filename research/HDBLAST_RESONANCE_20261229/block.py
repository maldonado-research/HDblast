"""Exact finite-time singlet dynamics at E-C=4. See block.md."""
import argparse
import csv
import itertools
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.linalg import expm


HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "HDBLAST_ACTIVATION_20261228" / "phases_320_512_1.csv"
TABLE = HERE / "block.csv"
J = 512


def require(condition, message):
    if not condition:
        raise ValueError(message)


def shifted(c):
    """Subtract c(c-1)/2 from the three singlet levels."""
    c = np.atleast_1d(c)
    h = np.zeros((len(c), 3, 3))
    h[:, 0, 0] = (4 - 2*c)/3
    h[:, 1, 1] = (1 - c)/3
    h[:, 2, 2] = -2
    h[:, 0, 1] = h[:, 1, 0] = 2*np.sqrt(c-2)/3
    h[:, 1, 2] = h[:, 2, 1] = np.sqrt(2*(c-3)/3)
    return h


def quadrature_matrix(c):
    """Build h by lowering ordered pairs on explicit Fock vectors and integrating."""
    eye = np.eye(4)
    e = [np.diag((eye[:i].sum(0) - i*eye[i])/math.sqrt(i*(i+1)))
         for i in range(1, 4)]
    e.extend((np.outer(a, b) + np.outer(b, a))/math.sqrt(2)
             for a, b in itertools.combinations(eye, 2))
    r, w = np.polynomial.legendre.leggauss(3)
    angles = 2*np.pi*np.arange(9)/9
    t, a, b = (arr.ravel() for arr in np.meshgrid((1+r)/2, angles, angles,
                                                  indexing="ij"))
    weights = np.repeat(w/162, 81)
    points = np.stack([np.sqrt(t)*np.cos(a), np.sqrt(t)*np.sin(a),
                       np.sqrt(1-t)*np.cos(b), np.sqrt(1-t)*np.sin(b)])
    modes = np.vstack([np.ones(len(t)), math.sqrt(2)*points,
                       2*np.einsum('kij,ix,jx->kx', e, points, points)])
    levels = [1] + [2]*4 + [3]*9
    np.testing.assert_allclose((modes * weights) @ modes.T, np.diag(1/np.array(levels)),
                               atol=2e-14, rtol=1e-14)
    states = [defaultdict(float) for _ in range(3)]

    def term(state, coeff, *quanta):
        extra = math.prod(math.factorial(m) for m in Counter(quanta).values())
        label = (0,)*(c-len(quanta)) + tuple(sorted(quanta))
        states[state][label] += coeff*math.sqrt(extra)

    for k, tensor in enumerate(e, 5):
        term(0, 1/math.sqrt(18), k, k)
        for i, j in itertools.product(range(4), repeat=2):
            if tensor[i, j]:
                term(1, tensor[i, j]/math.sqrt(18), i+1, j+1, k)
    for i, j in itertools.product(range(1, 5), repeat=2):
        term(2, 1/math.sqrt(192), i, i, j, j)
    lowered = defaultdict(lambda: np.zeros((3, len(t))))
    for index, state in enumerate(states):
        np.testing.assert_allclose(sum(v*v for v in state.values()), 1, rtol=1e-14)
        for label, coeff in state.items():
            occ = Counter(label)
            for i, j in itertools.product(occ, repeat=2):
                factor = math.sqrt(occ[i]*(occ[j] - int(i == j)))
                if factor:
                    rest = list(label)
                    rest.remove(i)
                    rest.remove(j)
                    key = (tuple(rest), levels[i]+levels[j])
                    lowered[key][index] += coeff*factor*modes[i]*modes[j]
    return 0.5*sum((v*weights) @ v.T for v in lowered.values())


def histories():
    data = defaultdict(list)
    with INPUT.open(newline="") as f:
        for row in csv.DictReader(f):
            values = data[row["src"], row["case"]]
            require(int(row["n"]) == len(values)+1, "out-of-order input")
            values.append(complex(float(row["x"]), float(row["y"])))
    require(len(data) == 8, "expected eight histories")
    for key, values in data.items():
        z = np.array(values)
        require(len(z) == 512 and np.all(np.abs(z) < 1), "invalid spectrum")
        require(abs(z[0])**2 < 0.91, "check tail estimate")
        yield key, z


def evolve(z, h, c, energy, vectors, unit_time):
    q = abs(z)**2
    vacuum = np.exp(0.5*np.arange(1, len(z)+1)**2 @ np.log1p(-q))
    j = np.arange(J)
    s = np.cumprod(np.r_[1, np.sqrt((2*j+1)/(2*j+2))*z[0].conjugate()])
    a = math.sqrt(4.5*vacuum)*s[1:]*z[2].conjugate()
    d = math.sqrt(3*vacuum)*s[:-1]*z[1].conjugate()**2
    weight = abs(a)**2 + abs(d)**2
    p, r = h[:, 1, 0]*a, h[:, 1, 2]*d
    k2 = abs(p+r)**2
    k3 = 2*(c-5)/3 * np.imag(p.conj()*r)
    incoherent = abs(p)**2 + abs(r)**2
    x, y = z[0]*z[2], z[1]**2
    f = 1 - q[0]
    exact = [vacuum*(4.5*q[2]*(1/math.sqrt(f)-1) + 3*q[1]**2/math.sqrt(f)),
             2*vacuum*abs(x+y)**2/f**1.5,
             4*vacuum/3*(x*y.conjugate()).imag*(4*q[0]-1)/f**2.5]
    np.testing.assert_allclose([weight.sum(), k2.sum(), k3.sum()], exact, rtol=3e-12)

    # Separate the two incoming amplitudes for a mixture of the endpoints.
    left = vectors[:, 1, :]*vectors[:, 0, :]*a[:, None]
    right = vectors[:, 1, :]*vectors[:, 2, :]*d[:, None]

    def amplitude(time, terms=left+right):
        # Initial overlap with V vanishes exactly for either incoming endpoint.
        return (np.expm1(-1j*energy*time)*terms).sum(axis=1)

    half = 6*(5-c)/(c*c-1)*(p-r)
    np.testing.assert_allclose(amplitude(3*np.pi), half, atol=3e-13*math.sqrt(weight.sum()),
                               rtol=3e-12)
    require(np.linalg.norm(amplitude(6*np.pi)) < 5e-13*math.sqrt(weight.sum()),
            "failed recurrence")
    delta = 1e-5
    plus, minus = abs(amplitude(delta))**2, abs(amplitude(-delta))**2
    np.testing.assert_allclose((plus+minus).sum()/(2*delta**2), exact[1], rtol=2e-7)
    np.testing.assert_allclose((plus-minus).sum()/(2*delta**3), exact[2],
                               rtol=1e-6, atol=1e-5*exact[1])
    for i in (0, 1, 3, 18, 62):
        v = expm(-1j*h[i]) @ np.array([a[i], 0, d[i]])
        np.testing.assert_allclose(v[1], amplitude(1)[i], rtol=1e-12,
                                   atol=2e-13*math.sqrt(weight[i]))
    return dict(weight=weight, K2=k2, K3=k3, K2_mix=incoherent,
                odd_0p01=abs(amplitude(0.01))**2, odd_0p1=abs(amplitude(0.1))**2,
                odd_1=abs(amplitude(1))**2, odd_minus1=abs(amplitude(-1))**2,
                odd_1_mix=abs(amplitude(1, left))**2 + abs(amplitude(1, right))**2,
                odd_3pi=abs(half)**2, odd_3pi_mix=(6*(5-c)/(c*c-1))**2*incoherent,
                odd_average=(abs(left+right)**2).sum(axis=1),
                odd_unit=abs(amplitude(unit_time))**2)


def rows():
    c = 4 + 2*np.arange(J)
    h = shifted(c)
    for count in (4, 6, 10):
        matrix = shifted(count)[0] + np.eye(3)*math.comb(count, 2)
        np.testing.assert_allclose(quadrature_matrix(count), matrix, rtol=2e-14, atol=2e-14)
    energy = np.column_stack([-2*c, -c-1, np.zeros(J)])/3
    values, vectors = np.linalg.eigh(h)
    np.testing.assert_allclose(values, energy, atol=5e-13, rtol=4e-15)
    with (HERE/"clock.csv").open(newline="") as f:
        times = {(r["src"], r["case"]): float(r["eta"])/(16*math.pi**2)
                 for r in csv.DictReader(f) if r["grid"] == "320_512_1"}
    for (src, case), z in histories():
        t = times[src, case]
        data = evolve(z, h, c, energy, vectors, t)
        for group in ("4", "all"):
            row = dict(src=src, case=case, C=group)
            row.update({k: v[0] if group == "4" else v.sum() for k, v in data.items()})
            row["conditional_1"] = row["odd_1"]/row["weight"]
            row["ratio_0p01"] = row["odd_0p01"]/(1.e-4*row["K2"])
            row["ratio_1"] = row["odd_1"]/row["K2"]
            row["ratio_unit"] = row["odd_unit"]/(t*t*row["K2"])
            yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate block.csv")
    records = list(rows())
    if parser.parse_args().write:
        with TABLE.open("w", newline="") as f:
            out = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
            out.writeheader()
            out.writerows(records)
    with TABLE.open(newline="") as f:
        reader = csv.DictReader(f)
        require(reader.fieldnames == list(records[0]), "unexpected columns")
        saved = list(reader)
    require(len(records) == len(saved), "unexpected number of rows")
    for row, found in zip(records, saved):
        for k, v in row.items():
            if isinstance(v, str):
                require(v == found[k], "unexpected row identifier")
            else:
                require(math.isclose(float(found[k]), v, rel_tol=5e-11), f"mismatch {k}")
    print("Singlet block checks passed for 8 spectra and", len(records), "rows.")


if __name__ == "__main__":
    main()

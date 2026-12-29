"""State-dependent speed limits and exact initial odd-count response on a round S³."""
from pathlib import Path
import csv
import math
import sys
import numpy as np

root = Path(__file__).resolve().parent
prev = root.parent / "HDBLAST_ACTIVATION_20261228"
unit = 16 * math.pi**2             # 8 times the volume of the unit three-sphere
ref = "320_512_1"


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save_check(name, data):
    if "--write" in sys.argv:
        with (root/name).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
    old = rows(root/name)
    assert len(data) == len(old)
    for row, test in zip(old, data):
        assert list(row) == list(test)
        for k,v in test.items():
            if isinstance(v, str):
                assert row[k] == v
            else:
                assert math.isclose(float(row[k]), v, rel_tol=3e-10, abs_tol=3e-13), (k,row[k],v)
    print(name, len(data), "verified")


def histories():
    cache = {}
    for row in rows(root/"clock.csv"):
        g = row["grid"]
        if g not in cache:
            cache[g] = rows(prev/f"phases_{g}.csv")
        src, case = row["src"], row["case"]
        q = [p for p in cache[g] if (p["src"],p["case"]) == (src,case)]
        assert [int(p["n"]) for p in q] == list(range(1, int(g.split("_")[1])+1))
        z = np.array([complex(float(p["x"]),float(p["y"])) for p in q])
        yield g, src, case, float(q[0]["r"]), float(row["eta"]), z


def quartic(u,v):
    # Enumerate unordered pairs (a,s-a) with weights counting their orientations.
    # Summing min(a,c) as a tail product avoids building a matrix of pairs.
    M = len(u)
    four = odd = incoherent = 0.
    for s in range(2,2*M+1):
        lo = max(1,s-M)
        i = np.arange(lo,s//2+1)
        j = s-i
        w = np.where(i==j,1,2)
        A = u[i-1]*u[j-1]
        B = v[i-1]*v[j-1]

        def tail(x):
            return (w*x)[::-1].cumsum()[::-1]

        total = tail(A*A)*tail(abs(B)**2) + abs(tail(A*B))**2
        four += total.sum() + (lo-1)*total[0] + 4*(i*w)@abs(A*B)**2
        if lo==1 and s>=4:
            F, G = A[0]*B[1:], B[0]*A[1:]
            odd += 2*w[1:]@abs(F+G)**2
            incoherent += 2*w[1:]@(abs(F)**2+abs(G)**2)
    return four, odd, incoherent


def moments(z):
    z = np.asarray(z, complex)
    n = np.arange(1.,len(z)+1.)
    assert np.max(abs(z)) < 1.
    u = 1/np.sqrt(1-abs(z)**2)
    v = u*z.conj()
    N = abs(v)**2
    A = n@N
    weight = 2*n*n*N*(1+N)
    D = .5 + N + 2*A/n
    four, odd, incoherent = quartic(u,v)
    mean = A*A + weight.sum()/4
    var = weight@D**2 + four
    charges = np.column_stack((np.ones_like(n),n))
    cov = (weight*D)@charges
    W = np.sqrt(weight)
    alpha,beta = np.linalg.lstsq(charges*W[:,None],D*W,rcond=None)[0]
    reduced = weight@(D-alpha-beta*n)**2 + four
    assert 0 <= odd <= four+1e-13 and four <= reduced <= var+1e-11
    assert np.isclose(reduced,var-cov@[alpha,beta],rtol=1e-10,atol=1e-10)
    return dict(mean=mean,var=var,cov_C=cov[0],cov_E=cov[1],alpha=alpha,gamma=beta,
                four=four,reduced=reduced,odd=odd,random_phase=incoherent)


def thermal(z):
    from scipy.optimize import brentq
    n = np.arange(1.,len(z)+1.)
    E = n**3@(abs(z)**2/(1-abs(z)**2))

    def excess(beta):
        y = np.exp(-beta*n)
        return n**3@(y/(1-y))-E

    b = brentq(excess, .01, 10.)
    return E,b,1/(1+math.exp(b))


def main():
    records = []
    windows = rows(prev/"release_windows.csv")
    for grid, src, case, r, eta, z in histories():
        E,b,target = thermal(z)
        m = moments(z)
        if grid == ref:
            key = lambda p: p["source"] == src and float(p["factor"]) == r
            q, = filter(key, windows)
            y, = filter(key, rows(prev/"counts.csv"))
            assert abs(float(q["energy"])-E) < 1.e-8 and abs(float(y["beta_Planck"])-b) < 1.e-9
            duration = float(q["tau4"])-float(q["tau_release"])
            assert duration/4 < eta < duration/float(q["release"])
        assert 0 < eta < .2 and target > .01
        speed = math.sqrt(m["reduced"])*eta/unit
        lower = math.asin(math.sqrt(target-.01))/speed
        records.append(dict(grid=grid,src=src,case=case,r=r,eta=eta,energy=E,beta=b,
                            target_odd=target,**m,unit_curvature=m["odd"]*(eta/unit)**2,
                            unit_ceiling=math.sin(min(math.pi/2,speed))**2,
                            lambda_necessary=lower))
    assert len(records)==32 and len({(d["grid"],d["src"],d["case"]) for d in records})==32
    assert min(d["lambda_necessary"] for d in records) > 1.
    save_check("rates.csv",records)


if __name__=="__main__":
    main()

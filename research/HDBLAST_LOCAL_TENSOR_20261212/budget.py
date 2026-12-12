"""Stress budgets for a fixed local pattern, conditional on the stated TT bound."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

FINE = Path(__file__).resolve().parent.parent / "HDBLAST_TENSOR_ECHO_20261212" / "fine.json"
DIGEST = "6e11c4f88df9a82ad34b906d2c75dc4187c80c1d461e5fd368e5ef1931539341"
A = Q("0.00146")
BAND = (1000, 1048)
REFERENCE = Q("0.001")
# Input from the compact TT calculation, for this radius and these orders only.
TT = Q("0.000009452")
PI_LO = Q("3.14159265358979323846264338")
PI_HI = Q("3.14159265358979323846264339")
V = 4 * PI_HI * A**3 / 3
N = sum(2*(ell-1)*(ell+3) for ell in range(BAND[0], BAND[1]+1))
GENERAL = 2 * N * A**3 / (15 * PI_LO)
ONE = 2 * (1024-1) * (1024+3)
SINGLE = 2 * ONE * A**3 / (15 * PI_LO)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def root_upper(x):
    """Round a positive rational square root up to 13 decimal places."""
    scale = 10**13
    n = isqrt(x.numerator * scale**2 // x.denominator) + 1
    require(Q(n-1, scale)**2 <= x < Q(n, scale)**2, "Invalid rounding")
    return Q(n, scale)


def limits(m):
    # Use a pressure budget M for the squared Frobenius norm at each point.
    tt = root_upper(TT * V * m)
    general = root_upper(GENERAL * V * m)
    single = root_upper(SINGLE * V * m)
    require(0 < tt < single < general, "Check the concentration inputs")
    return dict(frobenius_squared_limit=float(m),
                compact_tt_band_upper=float(tt),
                compact_tt_upper_over_reference=float(tt / REFERENCE),
                local_stf_band_upper=float(general),
                local_stf_order_1024_upper=float(single))


def budget(path):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == DIGEST, "Expected the archived 8192-step fine.json")
    rows = json.loads(raw)["rows"]
    require(A == Q(73, 50000) and BAND == (1000, 1048) and N == 102980458
            and TT == Q(2363, 250000000) and 0 < TT < SINGLE < GENERAL < Q(".013602"),
            "Wrong scope for the compact TT input")
    require(len(rows) == 4 and {(r["p"], r["sign"]) for r in rows}
            == {(0, -1), (0, 1), (1, -1), (1, 1)}, "Missing or repeated donor case")
    channel = {}
    for key, m, bound in [("p0", Q(2), "4.965e-7"), ("p1", Q(8, 3), "5.733e-7"),
                          ("shared", Q(14, 9), "4.379e-7")]:
        channel[key] = limits(m)
        require(root_upper(TT * V * m) < Q(bound)
                and root_upper(GENERAL * V * m) < Q("2.175e-5"), "Channel limit changed")
    donor = []
    for r in rows:
        p, sign, alpha = r["p"], r["sign"], Q(r["peak_share"])
        require(r["steps"] == 8192 and 0 < alpha <= 1 and 0 < r["front"]["s"] <= 0.005542,
                "Check history, peak channel share or onset")
        # The sampled maximum is enough for a necessary test of a fixed pattern.
        m = 2 / alpha**2 + Q(2*p*p, 3)
        require(Q(".07133") < root_upper(TT * V * m) / REFERENCE < Q(".07244")
                and root_upper(SINGLE * V * m) < Q(".000393")
                and GENERAL * V * m > REFERENCE**2, "Donor limit changed")
        donor.append(dict(p=p, sign=sign, peak_share=float(alpha), **limits(m)))
    return dict(radius=float(A), orders=BAND, band_dimension=N, steps=8192,
                compact_tt_fraction_input=float(TT), stf_fraction_upper=float(GENERAL),
                illustrative_reference=float(REFERENCE), fine_sha256=DIGEST,
                channel=channel, donor=donor)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fine", type=Path, default=FINE)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = json.dumps(budget(args.fine), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(report, encoding="utf-8")
    else:
        print(report, end="")

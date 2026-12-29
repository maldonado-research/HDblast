"""Reintegrate all reference and refinement histories for the release interval."""
from pathlib import Path
import sys, csv
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import jax

root = Path(__file__).resolve().parent
prev = root.parent / "HDBLAST_ACTIVATION_20261228"
sys.path.insert(0, str(prev))
from paths import cases, inputs, build, cut
from grazing import write, roots, cubic, event


def integrate(c, m, step):
    fn = jax.jit(build(c, m, True))
    with (prev/f"release_{c}_{m}_{step}.csv").open() as f:
        saved = {(row["src"], row["case"]):row for row in csv.DictReader(f)}
    for src in "BA":
        args = inputs(src, c, m, step)
        dt = np.asarray(args[-1])
        u = np.r_[0., np.cumsum(dt)]
        for case, r in cases.items():
            y, ok, ratio = map(np.asarray, fn(*args, cut*r))
            assert min(ok)>=0 and np.diff(y[:,0]).min()>0 and np.isfinite(y).all()
            off = event(y, dt, roots(cubic(y, dt))[-1])
            ref = saved[src, case]
            assert abs(off["R"]-float(ref["release"])) < 2e-8
            i = np.searchsorted(y[:,0],4) - 1
            end = brentq(CubicSpline(u, y[:,0]-4), u[i], u[i+1])
            duration = CubicSpline(u, y[:,5])(end) - off["tau"]
            eta = CubicSpline(u, y[:,13]/y[:,0]).integrate(off["u"], end)
            assert 0 < duration/4 < eta < duration/off["R"]
            print(c,m,step,src,case,eta,flush=True)
            yield dict(grid=f"{c}_{m}_{step}", src=src, case=case, release=off["R"],
                       duration=duration, eta=eta)


if __name__ == "__main__":
    data = [row for args in [(320,512,1),(320,256,1),(320,512,2),(640,512,1)]
            for row in integrate(*args)]
    write(Path(sys.argv[1]), data)

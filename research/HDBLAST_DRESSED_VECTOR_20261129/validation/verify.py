"""Compare two live interpolation resolutions with direct angular amplitudes at off-grid energies."""
import argparse
import ctypes
import json
import runpy
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

ref = runpy.run_path(str(Path(__file__).with_name("resolved.py")))


class Live:
    def __init__(self, library):
        self.lib = ctypes.CDLL(str(library))
        double = ctypes.c_double
        array = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
        counters = np.ctypeslib.ndpointer(np.uint32, flags="C_CONTIGUOUS")
        self.lib.set_table.argtypes = [ctypes.c_char_p]
        self.lib.set_table.restype = None
        self.lib.eval_points.argtypes = [double, double, ctypes.c_uint, array, array, array,
                                         ctypes.POINTER(double), ctypes.POINTER(double)]
        self.lib.eval_points.restype = None
        self.lib.draws.argtypes = [double, ctypes.c_uint, ctypes.c_uint, counters, ctypes.POINTER(double)]
        self.lib.draws.restype = None
        self.lib.detects_overflow.argtypes = [double]
        self.lib.detects_overflow.restype = ctypes.c_bool

    def load(self, path):
        self.lib.set_table(bytes(str(path), "utf8"))
        if not self.lib.detects_overflow(8300.*257):
            raise ArithmeticError("Unrecognized pair energy not rejected")

    def evaluate(self, s, z, boost=1.):
        local, global_upper = ctypes.c_double(), ctypes.c_double()
        z = np.ascontiguousarray(z.ravel())
        rate = np.zeros((2,len(z)))
        upper = np.zeros_like(z)
        self.lib.eval_points(s, (s/4)*boost, len(z), z, rate, upper,
                             ctypes.byref(local), ctypes.byref(global_upper))
        if np.any(rate<0) or np.any(rate>upper[None]*(1+1e-12)) or local.value > global_upper.value*(1+1e-12):
            raise ArithmeticError("Production probability bound failed")
        # Each channel returns d(v_Moller sigma)/dz in inverse daughter mass squared.
        return rate, upper, local.value, global_upper.value

    def sample(self, s, n, seed):
        bins, high = np.zeros((2,8),dtype=np.uint32), ctypes.c_double()
        self.lib.draws(s, n, seed, bins, ctypes.byref(high))
        if high.value > 1+1e-12:
            raise ArithmeticError("Draw exceeded angular envelope")
        return bins, high.value


def summary(exact, vals):
    out = []
    for i in range(2):
        row = vals[i]/exact[i]
        out.append(float(np.max(abs(row-1))))
    return out


def run(live, parent, tables, attempts):
    theory = ref["Reference"](parent)
    m = theory.spin.m
    short = ref["benchmarks"](2*m)
    random_x = np.array([.2, .7, .9829594597352044, 1., 1.0179, 1.5, 10., 71.8311, 240.])
    xs = np.unique(np.r_[short, random_x])
    records = []
    convergence = np.zeros((2,2))
    for x in xs:
        zp = ref["probes"](x,m)
        zq,w = ref["quadrature"](x,m,32)
        correction = theory.correction(x, theory.projection)
        exact = theory.differentials(x,zp,correction)
        exactq = theory.differentials(x,zq.ravel(),correction).reshape((2,)+zq.shape)
        exact_moments = ref["moments"](exactq,zq,w)
        # Check an independent angular grid and a finer partial-wave projection.
        zc,wc = ref["quadrature"](x,m,16)
        refined = theory.correction(x,theory.fine)
        coarser = theory.differentials(x,zc.ravel(),refined).reshape((2,)+zc.shape)
        comp = ref["moments"](coarser,zc,wc)
        for j in range(2):
            convergence[j] = np.maximum(convergence[j], np.abs(comp[j]/exact_moments[j]-1))
        records.append((x,zp,zq,w,exact,exact_moments))

    result = {}
    samples = []
    for resolution,table in tables:
        live.load(table)
        max_probe = np.zeros(2)
        max_total = np.zeros(2)
        max_quad = np.zeros(2)
        max_bins = np.zeros(2)
        max_forward = np.zeros(2)
        maximum_boost_error = maximum_bound_fraction = 0.
        worst = np.zeros(2)
        for i,(x,z,zq,w,target,moments) in enumerate(records):
            s = (x/m)**2
            beta = np.sqrt(1-4/s)
            vals, upper, local, global_upper = live.evaluate(s,z)
            with_boost, _, _, _ = live.evaluate(s,z,boost=10_000)
            maximum_boost_error = max(maximum_boost_error,float(np.max(abs(with_boost*1e4/vals-1))))
            maximum_bound_fraction = max(maximum_bound_fraction,local/global_upper,float(np.max(vals/upper)))
            # Exact comparison cross sections are measured in M^-2.
            norm = 2*beta*m*m
            errors = summary(target,vals/norm)
            worst = np.where(errors>max_probe,x,worst)
            max_probe = np.maximum(max_probe,errors)
            rates, _, _, _ = live.evaluate(s,zq)
            valsq = rates.reshape((2,)+zq.shape)/norm
            integrated = ref["moments"](valsq,zq,w)
            max_total = np.maximum(max_total, np.abs(integrated[0]/moments[0]-1))
            max_quad = np.maximum(max_quad, np.abs(integrated[1]/moments[1]-1))
            max_bins = np.maximum(max_bins,np.max(abs(integrated[2]-moments[2]),axis=1))
            max_forward = np.maximum(max_forward, np.abs(integrated[2][:,-1]/moments[2][:,-1]-1))
            if resolution=="production" and x in random_x:
                bins, upper_ratio = live.sample(s,attempts,18251+i)
                maximum_bound_fraction = max(maximum_bound_fraction,upper_ratio)
                for j,name in enumerate(ref["NAMES"]):
                    p = moments[0][j]*norm/local
                    probs = moments[2][j]*p
                    obs = bins[j]
                    pvalues = [binomtest(int(k),attempts,float(prob)).pvalue for k,prob in zip(obs,probs)]
                    az = (obs.sum()-attempts*p)/np.sqrt(attempts*p*(1-p))
                    samples.append(dict(x=x,model=name,counts=obs.tolist(),expected_per_draw=probs.tolist(),
                                        rate_z_score=float(az),minimum_exact_binomial_pvalue=float(min(pvalues))))
        result[resolution] = dict(table_rows=len(np.loadtxt(table)),maximum_relative_probe_error=max_probe.tolist(),
            worst_probe_energy=worst.tolist(), maximum_relative_total_error=max_total.tolist(),
            maximum_relative_quadrupole_error=max_quad.tolist(),maximum_absolute_angular_bin_probability_error=max_bins.tolist(),
            maximum_relative_forward_cone_probability_error=max_forward.tolist(),
            maximum_boost_scaling_error=maximum_boost_error, maximum_sampled_probability_ratio=maximum_bound_fraction)
        if (max(max_probe) > 1e-4 or max(max_total) > 5e-5 or max(max_quad) > 5e-5 or
                max(max_forward) > 1e-4 or maximum_boost_error > 1e-12):
            raise ArithmeticError("Direct scattering and the production tables disagree")
    if np.max(convergence)>1e-9:
        raise ArithmeticError("Direct reference quadrature is unconverged")
    min_p = min(r["minimum_exact_binomial_pvalue"] for r in samples)
    max_z = max(abs(r["rate_z_score"]) for r in samples)
    if min_p < .001/(len(samples)*8) or max_z > 6:
        raise ArithmeticError("Independent angular or integrated sampling discrepancy")
    return dict(angular_edges=ref["EDGES"].tolist(),energy_points=len(xs),minimum_energy_over_M=xs.min(),
                maximum_energy_over_M=xs.max(),reference_moment_refinement=convergence.tolist(),
                model_order=list(ref["NAMES"]),meshes=result,attempts_per_energy_and_model=attempts,
                smallest_unadjusted_angular_bin_pvalue=min_p,max_absolute_integrated_rate_z_score=max_z,
                sample_cases=samples)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("parent","envelope-dir","coefficient-dir","born-dir","coarse-table","production-table","output"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--attempts",type=int,default=262144)
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        lib=Path(tmp)/"adapter.so"
        subprocess.run(["c++","-O2","-shared","-fPIC","-std=c++17","-I",str(a.envelope_dir),
                        "-I",str(a.coefficient_dir),"-I",str(a.born_dir),
                        str(Path(__file__).with_name("adapter.cpp")),"-o",str(lib)],check=True)
        results=run(Live(lib),a.parent,[("coarse",a.coarse_table),("production",a.production_table)],a.attempts)
    a.output.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")

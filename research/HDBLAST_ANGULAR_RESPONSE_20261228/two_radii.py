"""Fixed two-radius test on new angular patterns and reflection amplitudes."""
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.interpolate import CubicSpline
root = Path(__file__).resolve().parent
sys.path.insert(0, str(root))
from finite import run

if not __debug__:
    raise SystemExit('Use assertions')

cutoff = .63325
fields = 'cells,k,degree,seed,eta,rho3,rho4,ratio,classified_correctly,max_wall_mass_error'


def compare(h, cells, spring, degree, seed, eta):
    assert h[0,2] < 3 < 4 < h[-1,2] and min(np.diff(h[:,2])) > 0
    assert min(h[:,6]) > 0 and min(h[:,7]) > 0 and np.all(np.isfinite(h))
    err = max(abs(h[:,10]))
    assert err < .00015
    a,b = CubicSpline(h[:,2], h[:,3], extrapolate=False)([3.,4.])
    assert min(a,b) > 0
    ratio = b/a
    correct = (ratio < cutoff) == (spring == 0)
    return [cells,spring,degree,seed,eta,a,b,ratio,int(correct),err]


def predict(job):
    n,k,degree,seed,eta = job
    h = run(n,k,eta,seed,.42,degree)
    row = compare(h,*job)
    print(job,float(row[7]),row[8],float(row[-1]),flush=True)
    return row


def check(data,write):
    p = root/'two_radii.csv'
    if write:
        np.savetxt(p,data,delimiter=',',fmt='%.14g',header=fields,comments='')
    ref = np.loadtxt(p,delimiter=',',skiprows=1)
    assert ref.shape == (28,10) and np.allclose(data,ref,rtol=2.e-6,atol=1.e-9)
    print("Matched",len(data),"trials at the fixed cutoff",cutoff)


if __name__ == '__main__':
    assert sys.argv[1:] in ([],['--write'])
    trials = [(5,1.e-12,v) for v in (.025,.075,.01,.10)] + [(4,s,.05) for s in (1.e-10,1.e-8,1.e-6)]
    jobs = [(n,k,*trial) for trial in trials for n in (160,320) for k in (0,200)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(predict,jobs))
    check(results,'--write' in sys.argv)

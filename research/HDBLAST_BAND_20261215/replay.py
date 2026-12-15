"""Check the analytic margins, independent solvers and all interactive samples."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Use an interpreter with assertions enabled")
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
folder = Path(__file__).resolve().parent
sys.path.insert(0, str(folder))
import numpy as np
import bounds
import check
import curves


def one_donor():
    # Keep configurations 0 and f only. Both spin branches and both flavor choices.
    psi, _, _, _, h0, v = check.prepare(8, 1, 1, .125, .25, 1, 96)
    size = len(psi)//5
    values = []
    for f in [1, 2]:
        use = np.r_[0:size, f*size:(f+1)*size]
        full = (h0+v)[use][:, use]
        end = check.expm_multiply(-9.7j*full, psi[use])
        work = -np.sum(end.conj()*(v[use][:, use]@end), axis=0)/4
        values.extend(work)
    assert max(abs(np.array(values)-values[0].real)) < 1e-11
    return values[0].real


def compare(records):
    html = (folder.parents[1]/'site/band/index.html').read_text(encoding='utf-8')
    raw, = re.findall(r'<script type="application/json" id="curves">(.*?)</script>', html, re.S)
    chart = json.loads(raw)
    assert set(chart) == {'3', '8'}
    single = one_donor()
    embedded, = re.findall(r'const single = 2\*([0-9.]+)/\(17/16\)', html)
    assert abs(single-float(embedded)) < 1e-10
    drift = checkerr = griderr = 0.
    for delta, rows in records.items():
        d = float(delta)
        scale = 1+d/2
        center = 585 if d == 1.5 else 485
        for (omega, name, ell), target in rows[50].items():
            if name == 'one':
                assert abs(single-float(target[3])) < 1e-9
                continue
            s = dict(check.PHASES)[name]
            result = curves.cell(omega, d, s, ell)
            key = str(d) if d else '0'
            saved = np.array(chart[str(omega)][key][name][('off', 'on')[ell]])
            assert saved.shape == result.shape == (651, 4)
            assert np.isfinite(saved).all() and np.isfinite(result).all()
            drift = max(drift, np.max(abs(result-saved)))
            assert np.max(abs(saved[:, 0]+saved[:, 2]-saved[:, 1]-saved[:, 3])) < 2.1e-10
            assert np.min(saved[:, :3]) >= -1e-10
            assert np.max(saved[:, 1]) <= 1+1e-10
            full, _ = check.means(omega, 1, 1, d, s, ell, center/50)
            checkerr = max(checkerr, max(abs(result[center]*scale-full)))
            terms = np.array([row[omega, name, ell] for row in rows[::10]], dtype=float)
            griderr = max(griderr, np.max(abs(result[center-5:center+6]*scale-terms)))
            if omega == 8 and d == .125:
                threshold = 2*single/(2*single-full[3])
                work = (1.46*single+.27*full[3])/scale
                print('Filling test', name, ell, 'p* = %.8f, W at p=.27 = %+.6f%%' %
                      (threshold, 100*work))
    assert drift < 1.1e-10 and checkerr < 1e-10 and griderr < 1e-9
    print('Peak differences against saved chart, full spin, integer grids:',
          '%.4g %.4g %.4g' % (drift, checkerr, griderr))


if __name__ == '__main__':
    compare(bounds.run())
    for script in ('lattice.py', 'check.py', 'bath.py', 'ramps.py'):
        subprocess.run([sys.executable, '-I', '-B', str(folder/script)], check=True)
    print('PASS: square pulse bounds, density thresholds, channel, ramps and chart')

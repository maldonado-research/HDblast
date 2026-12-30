"""Retest on a 1,280-cell grid. Recompute feedback and then replay the last iteration."""
from pathlib import Path
import argparse
import hashlib
import sys
import profiles


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('supply', type=Path)
    ap.add_argument('results', type=Path)
    ap.add_argument('--case', choices=profiles.CASES, nargs='+', default=profiles.CASES)
    args = ap.parse_args()
    path = args.supply.resolve()
    out = args.results.resolve()
    out.mkdir(exist_ok=True, parents=True)
    source = path/'bulk.py'
    raw = source.read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='37d24308e7c8e498f5cb9ab2379f43124703f0488521b7bab2b02495f98269a3'
    # Only widen the mesh-size assertion. Keep the time-step law of inputs().
    old = b'cells in (160,320,640)'
    assert raw.count(old)==1
    new = raw.replace(old,b'cells in (160,320,640,1280)')
    sys.path.insert(0,str(path))
    import collect_wave as launch
    mod = {'__file__':str(source)}
    exec(compile(new,str(source),'exec'),mod)
    launch.build, launch.inputs = mod['build'], mod['inputs']
    launch.grids['fine'] = (1280,*launch.grids['mesh'][1:])
    wave = launch.system('fine')
    diag = profiles.instrument(source,refine=True)
    solve = diag['jax'].jit(diag['build'](1280))
    profiles.GRIDS['fine'] = 1280
    for case in args.case:
        launch.calc('fine',case,out,wave)
        profiles.record(diag,solve,out,out,'fine',case)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()

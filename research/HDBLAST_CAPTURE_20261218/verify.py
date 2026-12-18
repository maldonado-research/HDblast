"""Read-only replay for the recoil and capture study. Run python3 -I -B verify.py."""
import csv
import hashlib
import io
import math
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def validate_files():
    for row in (HERE/'SHA256SUMS').read_text().splitlines():
        digest,name=row.split('  ')
        assert name==Path(name).name
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest, name
    print('All checksums match.',flush=True)


def compare_grid(string):
    with (HERE/'finite.csv').open(newline='') as f:
        original=list(csv.reader(f))
    computed=list(csv.reader(io.StringIO(string)))
    assert computed[0]==original[0] and len(computed)==len(original)==40
    for new,old in zip(computed[1:],original[1:]):
        assert len(new)==len(old)==11 and new[:2]==old[:2]
        for x,y in zip(new[2:],old[2:]):
            assert math.isclose(float(x),float(y),abs_tol=5e-11,rel_tol=1e-9)
    print('Antiperiodic grids match in 39 rows.',flush=True)


def crosscheck():
    def table(fn):
        with (HERE/(fn+'.csv')).open() as f:
            return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    spread,ens,shared=map(table,['spread','ensemble','shared'])
    assert len(spread)==len(ens)==3
    for sample,limit in zip(spread,ens):
        assert sample['r']==limit['r_ref']
        assert abs(sample['incoherent']-(sample['odd']+sample['even'])/2)<1.e-12
        assert abs(sample['odd_deep']+sample['odd_shallow']-sample['odd'])<1.e-12
        assert abs(sample['two_pole_fraction']-limit['above'])<1.e-4
    assert abs(spread[0]['odd_deep']-shared[-1]['odd_survival'])<1.e-11
    assert .981<spread[0]['odd_shallow']/spread[0]['odd']<.982
    assert abs(spread[1]['odd']-ens[1]['odd_late'])<.00012
    print('Static and scaled table comparisons passed.')



if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:]:
        raise SystemExit("Run without arguments")
    validate_files()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for name in ('watson','shared','finite','times','propagate','width','crossover','spread','ensemble','focus',
                 'capture','grid','resolution','variation'):
        print('Running',name,flush=True)
        p=subprocess.run([sys.executable,'-I','-B',str(HERE/(name+'.py'))],
                         cwd=HERE,env=env,check=True,text=True,
                         stdout=subprocess.PIPE if name=='finite' else None)
        if name=='finite':
            compare_grid(p.stdout)
    crosscheck()
    print('All fourteen computation scripts passed.')

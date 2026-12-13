"""Run archived checks from a clean checkout or the independent study ZIP."""
from pathlib import Path
from hashlib import sha256
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
TASKS={
    'bounds':[(f+'.py',) for f in ('closure','curlcheck','excursion','band','motion','restart','compare')],
    'kinetics':[('rotation.py',),('turn_rate.py',),('imbalance.py',),('response.py',)],
    'transport':[('envelope.py',),('paths.py',),('local.py',)],
    **{key:[('survey.py',key)] for key in
       ['controls','gradient','higher','primary0','primary1','variation0','variation1','time0','time1']},
    **{key:[('release.py',key)] for key in
       ['initial0','initial1','refine0','refine1','second0','second1','spatial0','spatial1','band0','band1']}
}

def check(path):
    for line in path.read_text().splitlines():
        expected,filename=line.split('  ',1)
        if sha256((path.parent/filename).read_bytes()).hexdigest()!=expected:
            raise ValueError(filename)


if __name__=='__main__':
    for name in ['SHA256SUMS','plan.sha256']:
        check(ROOT/name)
    subprocess.run([sys.executable,'-I','-B','prepare.py'],cwd=ROOT,check=True)
    for task in sys.argv[1:] or TASKS:
        for args in TASKS[task]:
            subprocess.run([sys.executable,'-I','-B',*args],cwd=ROOT,check=True,
                           env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
        print('Verified',task,flush=True)

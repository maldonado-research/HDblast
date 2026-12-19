"""Reproduce all turn searches and compare receiver-clock threshold estimates."""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import subprocess

here = Path(__file__).resolve().parent
target = 1.0568242627433


def rows(text):
    return [{k: float(v) if v else None for k,v in r.items()}
            for r in csv.DictReader(text.splitlines())]


def check(folder):
    exe = Path(folder)/'joint'
    subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','-Werror',
                    here/'joint.cpp','-o',exe],check=True)

    def run(*args):
        return rows(subprocess.check_output([exe,*map(str,args)],text=True))

    table = rows((here/'cases.csv').read_text())
    assert len(table) == 35
    for n in (256,512):
        changes = []
        for a,b in zip(table,run(n,1e-8),strict=True):
            assert (a['K'],a['P']) == (b['K'],b['P'])
            assert 2.2377 < b['turn'] < 3.671418026706 < b['cap_age'] < 4.671418026706
            assert 0 < b['turn_fraction'] < b['opening_fraction'] < 1
            assert 0 < b['density_ratio'] < b['yield_ratio'] < 1 < b['flux_ratio']
            assert -1e-11 < b['upper_ratio'] - b['flux_ratio'] < 1.001e-8
            assert b['entropy_age'] is None or b['entropy_age'] <= b['turn']
            for key in a:
                if key == 'splits':
                    continue
                if a[key] is None:
                    assert b[key] is None
                else:
                    assert abs(a[key]-b[key]) < (1e-9 if key=='flux_ratio' else 6e-6), (key,a,b)
            changes.append(abs(a['flux_ratio']-b['flux_ratio']))
        print('Steps per unit, maximum change in ratio',n,max(changes))

    def bracket(low,high):
        upper = run(512,1e-9,*low)[0]['upper_ratio']
        witness = run(512,1e-9,*high)[0]['flux_ratio']
        print('Threshold check (P,K), negative K denotes constant allowance',low,high,upper,witness)
        assert upper < target < witness

    for p,k in [('inf',7.86678823),(10,9.80991873),(4,14.28381148),
                (2,31.3475008),(1.5,80.15603029)]:
        bracket((p,k*.99999),(p,k*1.00001))
    for p,c in [(33.37022006,4.2),(6.14353749,4.5),(2.87741916,5),
                (1.66094457,6),(1.38366768,8),(1.31330752,10)]:
        bracket((p*.9999,-c),(p*1.0001,-c))
    for p,c in [(1.5,6.70527696),(2,5.50803851),(4,4.72254555)]:
        bracket((p,-c+.0001),(p,-c-.0001))
    assert abs(run(512,1e-9,2,-2)[0]['flux_ratio']-1.03035620234) < 1e-9
    print('All 35 cases and 14 numerical threshold checks passed.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    with TemporaryDirectory() as folder:
        check(folder)

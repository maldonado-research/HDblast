"""Check the archived input hashes, then reproduce the thirteen numerical tables."""
import argparse
from pathlib import Path
import csv
import hashlib
from math import isclose, isfinite
import sys

HERE=Path(__file__).resolve().parent
PREV=HERE.parent/'HDBLAST_SCALAR_POWER_20261214'
if not __debug__:
    raise RuntimeError('Enable assertions')
sys.path.insert(0,str(HERE))
sys.path.insert(1,str(PREV))
import affinity, charge, evolve, exit_test, hierarchy, memory, oscillator, persistence, refit, transport


def check(name,rows,count,write):
    assert len(rows)==count
    path=HERE/(name+'.csv')
    if write:
        with path.open('w') as f:
            out=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    with path.open() as f:
        for i,(expected,actual) in enumerate(zip(csv.DictReader(f),rows,strict=True)):
            assert list(expected)==list(actual)
            for k,x in actual.items():
                v=expected[k]
                if isinstance(x,str):
                    assert x==v
                else:
                    assert isfinite(x) and isclose(x,float(v),rel_tol=3e-6), (name,i,k,x,v)
    print('Verified',name,count,flush=True)


def run(write):
    for line in (PREV/'SHA256SUMS').read_text().splitlines():
        digest,path=line.split('  ')
        assert hashlib.sha256((PREV/path).read_bytes()).hexdigest()==digest, path
    check('hierarchy',hierarchy.run(PREV),48,write)
    check('entropy',exit_test.entropy_table(),30,write)
    check('oscillator',oscillator.run(PREV),32,write)
    check('charge',charge.run(),7,write)
    check('persistence',persistence.run(PREV),4,write)
    check('transport',transport.run(),96,write)
    check('evolve',evolve.run(),8,write)
    check('memory',memory.run(PREV),8,write)
    curves,points=refit.run()
    check('switch',curves,24,write)
    check('refit',points,20,write)
    check('affinity',affinity.run(),8,write)
    histories=affinity.remap()
    check('remap',histories,10,write)
    check('variation',affinity.vary(histories),35,write)
    print('Verified thirteen tables with 330 rows.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='Replace stored results')
    run(parser.parse_args().write)

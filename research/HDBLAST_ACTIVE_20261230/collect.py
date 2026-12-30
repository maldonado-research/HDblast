"""Combine launch diagnostics and project the released arrays onto weak-response data."""
import csv
import sys
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import odd_source,work_source


def save(dest,rows):
    rows=list(rows)
    with dest.open('w') as stream:
        writer=csv.DictWriter(stream,rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def combine(folder,out,tags):
    def read(name):
        with (folder/name).open() as f:
            yield from csv.DictReader(f)
    states=[r for tag in tags for r in read(tag+'_states.csv')]
    assert len(states)==3*len(tags)
    save(out/'states.csv',states)
    for fn in ('wall.csv','passes.csv'):
        save(out/fn,(r for tag in tags for b in '01' for r in read(tag+b+'_'+fn)))
    odd,work=[],[]
    for r in states:
        key=r['run']
        print(key,flush=True)
        f=tuple(float(r['f'+str(i)]) for i in range(1,5))
        a=np.load(folder/(key+'.npy'),allow_pickle=False)
        norm=np.linalg.norm(a)
        assert abs(norm-1)<1.e-9
        a/=norm
        odd.extend(odd_source.rows(key,a,f))
        work.extend(work_source.rows(key,a,f))
    save(out/'odd_gram.csv',odd)
    save(out/'work_modes.csv',work)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)<3:
        raise SystemExit('python3 -IB collect.py CACHE OUTPUT [GRID ...]')
    combine(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or
            ['pilot','time','mesh','middle','shift','wide'])

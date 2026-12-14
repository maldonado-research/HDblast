"""Regenerate all tables. Use --write only for deliberate regeneration."""
import argparse
import csv
import importlib.util
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np

HERE=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Keep assertions enabled.')
spec=importlib.util.spec_from_file_location('profiles',HERE/'profiles.py')
w=importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)

def table(name,data,write):
    path=HERE/(name+'.csv')
    if write:
        with path.open('w',newline='') as f:
            out=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
            out.writeheader()
            out.writerows(data)
    with path.open() as f:
        stored=list(csv.DictReader(f))
    assert len(stored)==len(data)
    for i,(old,new) in enumerate(zip(stored,data)):
        assert old.keys()==new.keys()
        for key,val in new.items():
            if isinstance(val,(int,str)):
                assert str(val)==old[key],(name,i,key,val)
                continue
            # Tiny signed differences are unstable in relative error.
            floor={'detector':2e-15,'shift':3e-14,'snapshots':1e-10,
                   'filter_scores':1e-12,'additional':1e-12,'spectral':1e-12}.get(name,0.)
            tol=5e-7
            if key in ('same_margin','swapped_margin','train_margin','retained','worst_relative','snr95'):
                tol=.001
            assert np.isclose(val,float(old[key]),rtol=tol,atol=floor),(name,i,key,val,old[key])
    print('Checked',path.name,len(data),flush=True)

def powers(write):
    design=w.load('design')
    env=w.load('envelope')
    table('design',design.run(),write)
    table('threshold',w.load('threshold').run(),write)
    table('envelope',env.run(design),write)
    table('invisible',env.invisible(design),write)
    return design

def main(write):
    d=powers(write)
    sensor=w.load('sensors')
    line=w.p.bg.read_line()
    with TemporaryDirectory() as tmp:
        step=w.p.build(tmp)
        data=sensor.evaluate(w,d,line,step,w.p.waves.build(tmp))
        data['additional']=sensor.new_cases(w,line,step)
    for name,rows in data.items():
        table(name,rows,write)
    print('All eleven detector study tables checked.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)

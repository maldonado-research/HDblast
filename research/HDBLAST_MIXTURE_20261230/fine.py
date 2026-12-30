"""Repeat both obstructions at 1,280 cells and compare initial pressures."""
import csv
from collections import defaultdict
from pathlib import Path
import sys

import compatibility
import compare_compatibility
import early
import jets
import radial
import transport

root = Path(__file__).resolve().parent

def evaluate(folder):
    runs = defaultdict(list)
    margins = defaultdict(list)
    for record in jets.records(folder, ('fine',)):
        name = record[0]
        row = dict(zip(jets.header(),record,strict=True))
        runs[name].append(transport.rowdata(row))
        margins[name].append(compatibility.check(row))
    assert len(runs)==3
    for name,rows in runs.items():
        path = folder/(name+'_fields.npz')
        assert compare_compatibility.check(path)==len(rows)
        data = radial.samples(path)
        first,_,_ = early.history(folder,'fine',name.split('_')[1])
        result = transport.summarize(name,rows)
        result.update(minimum=float(min(margins[name])),
                      max_relative=max(abs(data['s_n']/data['s_kg']-1)),
                      min_t=first['t'],at_R=first['R'],tOverE=first['tOverE'])
        print(name,result)
        yield result

if __name__=='__main__':
    if not __debug__ or len(sys.argv) not in (2,3) or sys.argv[2:] not in ([],['--write']):
        raise SystemExit('python3 -B fine.py FINE [--write]')
    records = list(evaluate(Path(sys.argv[1])))
    output = root/'fine.csv'
    if sys.argv[2:]:
        with output.open('w',newline='') as f:
            writer=csv.DictWriter(f, list(records[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(records)
    with output.open() as f:
        for new,old in zip(records,csv.DictReader(f),strict=True):
            assert old.keys()==new.keys() and old['run']==new['run']
            for key in old.keys()-{'run'}:
                assert abs(new[key]-float(old[key]))<1e-7*max(1,abs(new[key])),key

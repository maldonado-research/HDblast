"""Repeat the fixed C and E cuts using the independent complex mode tables."""
from csv import DictReader
from math import fsum
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from counts import affinity, save, squeezed

SETTINGS = ('320_512_1', '640_512_1', '320_256_1', '320_512_2')


def read(path):
    with path.open() as f:
        return list(DictReader(f))


def study(folder, grid):
    spectra = {}
    cells, modes, refine = map(int, grid.split('_'))
    for row in read(folder / f'phases_{grid}.csv'):
        level = spectra.setdefault((row['src'],row['case']), [])
        n, q = int(row['n']), float(row['x'])**2 + float(row['y'])**2
        assert n == len(level)+1 and 0 <= q < 1
        level.append((n,q/(1-q)))
    assert len(spectra) == 8 and all(len(a) == modes for a in spectra.values())
    laws = {case:squeezed(levels) for case,levels in spectra.items()}
    for p,q in laws.values():
        assert max(abs(fsum(x)-1) for x in (p,q)) < 1e-11
    for b in ['nominal','lower','middle','upper']:
        for a in ([b] if b == 'nominal' else [b,'nominal']):
            A,B = ('A',a), ('B',b)
            result = dict(cells=cells,modes=modes,refine=refine,A=a,B=b)
            for label,cut,p,q in zip(('E','C'),(122,12),laws[A],laws[B]):
                fa, fb = (fsum(t[:cut//2+1]) for t in (p,q))
                result[label+'_rule'] = (1+fa-fb)/2
                result[label+'_TV'] = fsum(max(x-y,0.) for x,y in zip(p,q))
            result['resolved_upper'] = affinity(spectra[A],spectra[B])[1]
            yield result


def main():
    if not __debug__:
        raise RuntimeError('Verification requires Python assertions')
    if '--write' in sys.argv:
        phases, summary = map(Path,sys.argv[1:3])
    else:
        phases = summary = ROOT
    limits = read(summary / 'limits.csv')
    controls = [item for label in SETTINGS for item in study(phases,label)]
    assert len(limits) == len(controls) == 28
    reference = read(ROOT / 'decisions.csv')
    factors = {'lower':0, 'middle':1, 'upper':2, 'nominal':3}
    other = read(ROOT / 'affinity.csv')
    errors, reverse = [], []
    for t,v in zip(controls,limits,strict=True):
        assert all(str(t[k])==v[k] for k in ('cells','modes','refine','A','B'))
        errors += [abs((1+t['E_TV'])/2-float(v['energy'])),
                   abs(t['resolved_upper']-float(v['number_bound']))]
        if (t['cells'],t['modes'],t['refine']) != (320,512,1):
            continue
        i = factors[t['B']]
        group = 'reference' if t['A']=='nominal' else 'common'
        reverse.append(abs(t['resolved_upper']-float(other[i]['accuracy_upper_A_'+group])))
        for label,row in [('E',reference[i]),('C',reference[i+4])]:
            cut = (1+float(row['A_'+group+'_CDF'])-float(row['B_CDF']))/2
            reverse += [abs(cut-t[label+'_rule']),
                        abs(float(row['TV_vs_A_'+group])-t[label+'_TV'])]
    print('Max discrepancy from limits.csv',max(errors))
    print('Max discrepancy from outgoing.csv statistics',max(reverse))
    assert max(errors) < 2e-10 and max(reverse) < 1e-7
    save('phase_control.csv',controls)


if __name__ == '__main__':
    main()

"""Cross-table checks of the stated ordering, reversals and bounds."""
from pathlib import Path
import csv

root=Path(__file__).resolve().parent
prior=root.parent/'HDBLAST_PROBE_20261229'


def read(name):
    with name.open() as f:
        return list(csv.DictReader(f))


def check():
    co={(r['run'][:-4],r['stage']):r for r in read(prior/'correlations.csv') if r['run'].endswith('_150')}
    da={(r['run'],r['stage'],r['mode']):r for r in read(root/'dark.csv')}
    pts={(r['run'],r['stage'],r['mode'],float(r['theta'])):r for r in read(root/'paths.csv')}
    assert len(pts)==216 and len(da)==36
    for g in ('three','adapt','large','full'):
        cases=[('B10b0_'+g,'pulse'),('B10b1_'+g,'ground'),('B10b1_'+g,'pulse')]
        for k in cases:
            p,d,s=[pts[*k,m,.15] for m in ('prepared','dephased','shifted')]
            assert float(p['covered'])>.997
            assert float(p['odd_min'])>float(d['odd_max'])
            assert float(d['odd_min'])>float(da[*k,'shifted']['odd_max_phase15'])
            assert float(s['odd_max'])<float(da[*k,'shifted']['odd_max'])<.001
            assert float(p['delta_min'])>0
        for mode in ('prepared','dephased'):
            a,b,c=[pts[*k,mode,.15] for k in cases]
            assert float(a['odd_max'])<float(b['odd_min'])<float(b['odd_max'])<float(c['odd_min'])
        for k in cases[:2]:
            r=co[k]
            if g=='full':
                assert float(r['forward'])<float(r['reverse'])
                assert float(pts[*k,'prepared',.1]['delta_min'])>0
                assert float(pts[*k,'shifted',.15]['delta_max'])<0
        q=pts[*cases[2],'prepared',.15]
        print(g,'offset interval',q['odd_min'],q['odd_max'])
    assert min(float(r['ratio']) for r in read(root/'higher.csv'))>12.66
    print('Control ordering, phase contrast, transfer reversal and competing process verified')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    check()

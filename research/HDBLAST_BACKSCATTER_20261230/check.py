"""Regression checks against independent radial results and the recorded wave."""
import csv
import math
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parent
previous=root.parent/'HDBLAST_STREAMS_20261230'
read=runpy.run_path(str(root/'run.py'))['read']
for name in ['launch.csv','waves.csv']:
    assert (root/name).read_bytes()==(previous/name).read_bytes()
with (root/'waves.csv').open() as f:
    wave=next(r for r in csv.DictReader(f) if r['run']=='fine_disabled')
dust=read(previous/'dust.csv')
runs=read(root/'runs.csv')
assert len(runs)==24
paths=read(root/'paths.csv')
assert len(paths)==9*259
for n,count in [(2064,9),(4128,9),(8256,6)]:
    current=[d for d in runs if d['steps']==n]
    assert len(current)==count
    for d in current:
        assert all(map(math.isfinite,d.values()))
        scale=(2064/n)**2
        assert d['minD']>1.73
        assert max(d[k] for k in 'inner outer kerr source wall charge packets'.split())<1.4e-7*scale
        assert d['action']<1.6e-6*scale and d['angleerr']<6e-8*scale
        assert max(d[k] for k in 'thrust split Pcheck jcheck'.split())<1e-13
        if d['mu']==1:
            old=next(r for r in dust if r['steps']==n and r['f']==d['f'])
            keys='s y Sigma R tau rho k ms m energy wallWork sourceWork fresh incident returned hit storedQ freshQ chargeGap impulse loadR'
            assert max(abs(d[k]-old[k]) for k in keys.split())<1.2e-8*scale
        if n==4128:
            series=[r for r in paths if all(r[k]==d[k] for k in ['mu','f','end'])]
            assert len(series)==259 and series[-1]['u']==.516
            assert all(d[k]==series[-1][k] for k in 's y R tau rho k m energy loadR hit first'.split())
    sweep={d['mu']:d for d in current if d['f']==.5}
    for m,front in [(1,.22245062),(.95,.24472949),(.9,.27131259),(.8,.34067028),(.7,.43983218)]:
        if m in sweep:
            assert abs(sweep[m]['first']-front)<2e-7
    assert sweep[1]['y']<-.011 and sweep[.9]['y']>.0028
    assert .0012<1-sweep[.9]['energy']/sweep[1]['energy']<.0013
    for m in sweep:
        if m<.64:
            assert sweep[m]['first']==-1 and sweep[m]['hit']==0
    d=next(d for d in current if d['f']>.8)
    assert .048<d['last']<.049
    ratio=d['rho']*d['R']**3/float(wave['stored'])
    err=max(abs(d[k]-float(wave[k])) for k in ['R','y','energy'])
    assert 1.947<ratio<1.949 and err<(1e-10 if n==2064 else 4.1e-7)
    print(n,'steps, max fit residual',err,'stored ratio',ratio)
print('Radial controls, arrival, impulse, storage, balances and paths verified.')

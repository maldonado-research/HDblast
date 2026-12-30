"""Test the angular inverse problem, probe fronts, controls and saved solver tables."""
import csv
from fractions import Fraction as Q
import math
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit("Enable assertions")
root=Path(__file__).resolve().parent
prev=root.parent/'HDBLAST_BACKSCATTER_20261230'

def read(file):
    with file.open() as fp:
        for d in csv.DictReader(fp):
            yield {k:v if k in ('case','input','run') else float(v) for k,v in d.items()}

def nodes(z):
    a,b,c,d=z
    det=a*c-b*b
    assert det>0
    return (a*d-b*c)/det,(b*d-c*c)/det

def angular():
    M,G,F=Q(7,8),Q(5,4),Q(1345,2496)
    z=G-F,F,1-F,M-1+F
    low,high=Q(3,10),Q(23,25)
    assert nodes(z)==(low+high,low*high)
    assert 4*F+M-3==Q(19,624)
    for key,l,t,u,v in [('C',Q(1,10),Q(493,755),Q(77,10020),Q(1025,1572)),
                        ('D',Q(1,4),Q(139,173),Q(35,766),Q(67,136))]:
        assert 0<l<low<t<high<1 and 0<u<1-v<1
        assert t==(z[3]-(1+l)*z[2]+l*z[1])/(z[2]-(1+l)*z[1]+l*z[0])
        support=[(l,u),(t,1-u-v),(Q(1),v)]
        assert tuple(sum(w*x**i/(x*(1+x)) for x,w in support) for i in range(4))==z
        assert nodes([x-v/2 for x in z])==(l+t,l*t)
        for r in data:
            if r['case']==key:
                assert r['mu2']==1 and r['f']==.5
                for name,value in zip(('mu0','mu1','share','share2'),(l,t,u,v)):
                    assert abs(r[name]-float(value))<1e-14

data=list(read(root/'runs.csv'))+list(read(root/'extra.csv'))
assert len(data)==110
angular()
prior=list(read(prev/'runs.csv'))
for name in ['launch.csv','waves.csv']:
    assert (root/name).read_bytes()==(prev/name).read_bytes()
waves={d['run']:d for d in read(root/'waves.csv')}
assert len(waves)==9
for name in waves:
    rows=list(read(root/('launch.csv' if name=='fine_disabled' else name+'.csv')))
    assert len(rows)==4129 and rows[0]['L']==0
    assert all(abs(d['u']-i/8000)<1e-13 and d['L']>=0 and abs(d['w'])<=1 for i,d in enumerate(rows))
control=runpy.run_path(str(prev/'front.py'))
background,_=control['background'](control['launch'](root/'launch.csv'),1)
grids={}
for n in (1032,2064,4128,8256):
    subset=[d for d in data if d['steps']==n]
    r=grids[n]={d['case']:d for d in subset}
    assert len(subset)==len(r)==(11 if n==8256 else 33)
    scale=(4128/n)**2
    for d in subset:
        assert all(math.isfinite(x) for x in d.values() if isinstance(x,float))
        assert d['minD']>.92 and min(d[k] for k in ('Sigma','k','C','ms','energy'))>0
        assert abs(d['hit']-d['hit0']-d['hit1']-d['hit2'])<1e-13
        assert max(d[k] for k in ('pressure','flux','thrust','split'))<1e-12
        assert max(d[k] for k in ('inner','source','wall','charge','packets','momentum'))<scale*1.2e-8
        assert d['predicted']<scale*7e-8
        if d['coupling']:
            assert max(d['outer'],d['kerr'])<scale*7e-8 and d['action']<scale*4e-7
    bad=r['omitted']
    assert 1.55e-4<bad['mass']<1.56e-4 and .00188<bad['action']<.00190
    assert abs(bad['mass']-bad['badMass'])<scale*4e-8
    assert r['lower']['y']>0>r['upper']['y']
    assert r['B']['y']>.0034 and r['A']['y']<-.004
    assert 4.827e-5<r['A']['C02']-r['B']['C02']<4.828e-5
    assert 1.931e-6<r['A']['tau02']-r['B']['tau02']<1.932e-6
    c,d=r['C'],r['D']
    assert c['y']<-.0011<0<.00124<d['y'] and 1<c['energy']/d['energy']<1.00035
    assert 1.18e-6<c['C02']-d['C02']<1.19e-6
    assert c['first0']==d['first0']==-1 and .33<d['first1']<.34<.49<c['first1']<.50
    assert max(abs(x['first2']-r['A']['first1']) for x in (c,d))<1e-10
    sequence=['B','lower','upper','A'] if n==8256 else ['B','T92','lower','upper','T94','T96','T98','A']
    assert all(r[p]['y']>r[q]['y'] and r[p]['C02']<r[q]['C02'] for p,q in zip(sequence,sequence[1:]))
    for key in sequence:
        x=r[key]
        a,l,t=x['share'],x['mu0'],x['mu1']
        assert abs(a*l+(1-a)*t-7/8)<1e-14 and abs(a/l+(1-a)/t-5/4)<1e-14
        assert x['first0']==-1 and x['hit0']==0<x['hit1']
        if n==4128:
            probe=control['trace'](t,background)
            assert probe['kind']=='source' and abs(probe['u']-x['first1'])<5e-8
    if n!=8256:
        for field in ('R','y','energy','tau','storedQ','m','hit','pi'):
            assert abs(r['A'][field]-r['swapped'][field])<1e-12
        assert r['split']['badMass']<1e-20
        if n==4128:
            ref,=[x for x in prior if x['steps']==n and x['f']==.5 and x['mu']==x['end']==.9]
            for field in ('R','y','energy','tau','storedQ','m','hit'):
                assert abs(ref[field]-r['split'][field])<1e-7
        for name in waves:
            suffix='' if name=='fine_disabled' else '_'+name
            a,b=r['A'+suffix],r['B'+suffix]
            assert .00745<b['y']-a['y']<.00747 and b['y']>0
            assert (a['y']>0)==name.endswith('offset')
            assert 1<a['energy']/b['energy']<1.001
    assert waves['fine_disabled']['energy']<waves['fine_centered']['energy']<waves['fine_offset']['energy']
    assert r['transfer']['energy']>r['centered']['energy']>r['offset']['energy']
    assert r['transfer']['y']<r['centered']['y']<r['offset']['y']<0
    print(n,len(subset),'cases, A B C D velocities',*[r[k]['y'] for k in 'ABCD'])
for key,x in grids[8256].items():
    y=grids[4128][key]
    assert abs(x['y']-y['y'])<5e-8 and abs(x['energy']-y['energy'])<2e-9
paths={}
for d in read(root/'paths.csv'):
    history=paths.setdefault(d['case'],[])
    assert abs(d['u']-.002*len(history))<1e-14
    history.append(d)
assert len(paths)==17
for key,h in paths.items():
    assert len(h)==259
    for k,v in h[-1].items():
        if k in grids[4128][key]:
            assert v==grids[4128][key][k]
    assert h[100]['C']==grids[4128][key]['C02']
for i,tol in [(115,1e-6),(150,5e-5)]:
    ratio=paths['C'][i]['hit']/paths['D'][i]['hit']
    print('Return energy ratio at',i*.002,ratio)
    assert abs(ratio-34850/26331)<tol

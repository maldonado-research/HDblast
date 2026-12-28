"""Verify activation, response and comparison tables with Python 3.12."""
from pathlib import Path
from collections import defaultdict
import csv,math
root=Path(__file__).resolve().parent
assert __debug__

def read(name):
    with (root/(name+'.csv')).open() as f:
        return [dict((k,v if k in ('case','quantity','src','A','B','source','label') or v=='' else float(v))
                     for k,v in row.items()) for row in csv.DictReader(f)]
def near(a,b,rtol=1.e-9,atol=1.e-13):
    assert math.isclose(a,b,rel_tol=rtol,abs_tol=atol),(a,b)
def grid(a):
    return tuple(int(a[k]) for k in ('cells','modes','refine'))
def key(a):
    return (a['src'],a['case'],*grid(a),a['i'])
def B(label,i,m=512,c=320):
    return 'B',label,c,m,1,i

fold={grid(x):x for x in read('fold')}
ref=fold[320,512,1]
assert len(fold)==7 and .91127<ref['r']<.91128
for t in fold.values():
    assert abs(t['x'])<2.e-11 and abs(t['vX'])<2.e-10 and t['acc']>0 and t['xr']<0
    near(t['xr'],t['xr5'],2.e-6)
    near(t['xr'],t['xr8'],2.e-6)
    for coef,speed in [('CR','vR'),('CT','clock')]:
        near(t[coef],2*t[speed]*math.sqrt(-2*t['xr']/t['acc']))
    near(t['CR'],ref['CR'],.005)
near(ref['r'],fold[640,512,1]['r'],0,4.e-7)
near(ref['r'],fold[320,512,2]['r'],0,4.e-10)
for x in read('switch_tangency'):
    near(x['factor'],fold[320,128,1]['r'],0,4.e-7)
    near(x['R'],fold[320,128,1]['R'],0,6.e-7)
scan=read('scan')
assert len(scan)==50
for a in scan:
    t=fold[grid(a)]
    h=a['dr']
    assert a['xmin']*h<0 and a['changes']==(4 if h>0 else 2)
    assert a['first']<a['Rmin']<a['last']<4 and a['work']<2.e-8
    for width,coef in [('gapR','CR'),('gapTau','CT')]:
        if h<0:assert a[width]==0
        elif h<=1.e-6:near(a[width],t[coef]*math.sqrt(h),3.e-4)
assert any(a['sampled']==2 and a['changes']==4 for a in scan)

g=defaultdict(list)
for a in read('derivatives'):
    r=g[key(a)]
    assert a['n']==len(r)+1
    r.append((a['gx'],a['gy'],a['gN']))
mom={key(a):a for a in read('moments')}
assert len(mom)==60 and sum(map(len,g.values()))==19968
for k,row in mom.items():
    if k[-1]==-1:
        parts=[(*k[:-1],i) for i in range(4) if (*k[:-1],i) in mom and mom[(*k[:-1],i)]['quantity'].startswith('R')]
        near(row['value'],sum((-1)**(i+1)*mom[x]['value'] for i,x in enumerate(parts)))
        data=[[sum((-1)**(i+1)*g[x][j][l] for i,x in enumerate(parts)) for l in range(3)] for j in range(k[3])]
    else:
        data=g[k]
    assert len(data)==k[3]
    var=m3=excess4=bound=0.
    for j,(x,y,h) in enumerate(data,1):
        v=(x*x+y*y)/2
        var+=v
        m3+=2*v*h/j**2
        excess4+=4*v*(v+h*h/j**2)/j**2
        bound+=4*v**2/j**2
    near(math.sqrt(var),row['sd'])
    if row['quantity']=='R1':
        assert row['sd']<5.e-12 and row['skew']==row['excess']==''
    else:
        near(m3/var**1.5,row['skew'])
        near(excess4/var**2,row['excess'])
        assert excess4>=bound+m3*m3/var-1.e-14
print('Recomputed',len(mom),'responses from',sum(map(len,g.values())),'level derivatives')
for a in read('probes'):
    h=g[B(a['label'],a['i'])][int(a['level'])-1][int(a['axis'])]
    near(a['fine'],h,4.e-6,2.e-8)
    near(a['coarse'],h,6.e-6,2.e-8)
for a in read('switch_response'):
    val=g[B(a['case'],a['event']-1,128)][9][0]
    near(a['implicit'],val,0,4.e-5)
    near(a['dR_deps'],a['implicit'],0,1.e-9)
pairs=read('pairs_320_512_1')
assert len(pairs)==10
slope=g[B('fold',0)][9][0]
for a,b in zip(pairs[::2],pairs[1::2],strict=True):
    h=a['epsilon']
    assert h==-b['epsilon']>0 and a['E0']==b['E0']
    near(a['E0'],10*h*h/(1-h*h/100))
    near(a['first'],b['first'],0,2.e-12)
    assert a['changes']==4 and b['changes']==2
    if h<=.0001:
        near(a['gapR'],ref['CR']*math.sqrt(slope*h/ref['xr']),2.e-4)
        near((a['xmin']-b['xmin'])/(2*h),slope,2.e-6)
print('Fold, physical seeds, alternate coordinates and direct derivative checks passed')

ev=defaultdict(list)
for a in read('events'):
    ev[a['src'],a['case'],a['cells']].append(a)
for (src,label,c),events in ev.items():
    for j,a in enumerate(events):
        assert a['index']==j+1 and (-1)**j*a['vX']>0
        if c==320:
            near(mom[src,label,c,512,1,j]['value'],a['R'])
            near(ev[src,label,640][j]['R'],a['R'],0,2.e-5)
paths=defaultdict(list)
for a in read('paths'):
    paths[a['src'],a['case']].append(a)
assert len(paths)==5
for (s,r),rows in paths.items():
    cuts=[i for i,(a,b) in enumerate(zip(rows,rows[1:])) if (a['X']>0)!=(b['X']>0)]
    assert cuts==[a['i'] for a in ev[s,r,320]]
    assert all(a['E']==0 for a in rows[:cuts[0]+1])
    near(rows[-1]['E'],mom[s,r,320,512,1,len(cuts)]['value'])
assert len(read('limits'))==28 and len(read('witness'))==128
for a in read('witness'):
    if a['size']==128:
        assert a['advantage']>dict(lower=.017,middle=.007,upper=.004,nominal=.00002)[a['case']]
    if a['size']==64 and a['case']=='lower':
        assert a['advantage']>.011
for a in read('limits'):
    if a['A']==a['B']:
        assert a['energy']<.52 and a['pure']<.6 and a['twirled']>a['number_bound']
    assert a['tail']<2.e-14
print('Profiles, events and measurement limits passed')

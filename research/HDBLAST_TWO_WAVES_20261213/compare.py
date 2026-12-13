"""Cross-check archived trajectories and recompute the headline comparisons."""
from pathlib import Path
import json
from math import sqrt
from collections import defaultdict

root=Path(__file__).resolve().parent
def read(name):
    return json.loads((root/(name+'.json')).read_text())

cases=read('results')
solo=read('memory')
control=read('neutral')
old=read('base/base/runs')['runs']
errors=defaultdict(float)


def check(label,x,y,tol):
    err=abs(x-y)
    if not err<=tol:
        raise ArithmeticError((label,x,y,err))
    errors[label]=max(errors[label],err)


def require(ok,label):
    if not ok:
        raise ArithmeticError(label)


require(len(cases)==42,'survey size')
for p in '01':
    def case(tag):
        return cases[tag+p]
    for tag in ['full','reduced']:
        for k,b in [('peak','peak'),('dip','end')]:
            a=case(tag)[k]
            v=solo[p][tag]['fine'][b]
            check('history time',a['s'],v['s'],.02)
            check('history field',a['electric'],v['electric'],2.3e-8)
            check('history energy relative',a['D']/v['D'],1,4.1e-6)
            check('history count relative',2*a['pairs']/v['both'],1,1.1e-6)
    for k in ['peak','end']:
        a=case('long')[k]
        v=old['fresh'+p+'-16384'][k]
        check('old time '+k,a['s'],v['s'],.35)
        check('old energy relative',a['D']/v['D'],1,1.1e-4)
        if k=='peak':check('old peak field',a['electric'],v['electric'],2e-9)
    v=control['main'+p][7]
    require(v['fraction']==.001 and v['stall'],'control fraction')
    for tag in ['neu','nf','off']:
        a=case(tag)['end']
        check('turn time',a['s'],v['end']['s'],.001)
        check('turn density',a['r12'],v['end']['r12'],5e-10)
        require(a['H']<0 and .158<a['crest']<.161 and .93<a['r12']/a['energy']<.934,
                'scalar turn')
    a=case('fine')
    for tag in ['mix','coarse','fine','order','launch']:
        d=case(tag)
        for cell in d['local']:
            require(sum(e['peak'] for e in cell['extrema'])==4+int(p),'crest count')
        check('mixed zero',d['end']['s'],a['end']['s'],1.01)
        check('mixed peak',d['peak']['electric'],a['peak']['electric'],3e-7)
        check('mixed share',d['fraction'],a['fraction'],2.1e-5)
        check('mixed crossing current',d['odd']['J3']/a['odd']['J3'],1,.0001)
        v=d['end']
        check('long work',v['W3']-v['R3']+v['K3'],0,1e-12)
        require(0<-v['K3']<.00046*v['K12'] and d['odd']['J3']>0,'small reverse work')
    check('reported share',a['fraction'],[.540,.334][int(p)],.0005)
    v=case('crfine')
    for tag in ['cross','forget','crfine']:
        d=case(tag)
        require(len(d['local'][1]['zeros'])==2 and not d['local'][0]['zeros'],'extension zeros')
        check('second zero',d['local'][1]['zeros'][1],v['local'][1]['zeros'][1],.7)
        for k in ['deadline','atTurn','end']:
            x=d[k]
            require(x['u']>.154 and x['K3']>0 and x['density']<2.5e-26,'continuation')
            check('continuation D relative',x['D']/v[k]['D'],1,5e-5)
    x=case('shape24')['peak']
    check('spatial maximum',x['electric'],case('shape16')['peak']['electric'],5e-9)
    w=case('full')['peak']
    require(x['electric']>w['electric']>x['electric']/sqrt(11),'supremum vs rms')
    print('Pulse',p,'crests',4+int(p),'turn',case('nf')['end']['s'],'fraction',a['fraction'],
          'at turn',v['atTurn']['u'],'late K3',v['end']['K3'])
print('Maximum differences')
for k,v in sorted(errors.items()):
    print(' ',k,v)

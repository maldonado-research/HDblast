"""Verify archived inferences from the published columns with the standard library alone."""
import csv
import math
from pathlib import Path
from collections import defaultdict

root=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Enable assertions')


def read(name):
    with (root/(name+'.csv')).open() as f:
        return [{k:(v if k in ('quantity','case','source') else float(v))
                  for k,v in row.items() if v} for row in csv.DictReader(f)]


def same(a,b,tol=2e-13):
    assert math.isclose(a,b,rel_tol=1e-10,abs_tol=tol),(a,b)


def grid(r):
    return r['cells'],r['modes'],r['refine']


def dot(a,b):
    return math.fsum(x*y for x,y in zip(a,b,strict=True))/2


def sd(a):
    return math.sqrt(dot(a,a))


def combine(a,b,u=1.,v=-1.):
    return [u*x+v*y for x,y in zip(a,b,strict=True)]


def mag(g):
    return [math.hypot(x,y) for x,y in zip(g[::2],g[1::2],strict=True)]


def load():
    table={(grid(r),r['quantity']):r for r in read('pairs')}
    col=defaultdict(list)
    for r in read('gradients'):
        z=col[grid(r),r['source'],r['quantity']]
        assert 2*(r['n']-1)==len(z) and 1<=r['n']<=r['modes']
        z.extend((r['gx'],r['gy']))
    for key,s,name in col:
        assert len(col[key,s,name])==2*key[1]
    for (key,name),v in table.items():
        if name=='shape':
            for s in 'AB':
                h,l=(table[key,x][s] for x in ('k_7','k_5'))
                same(100*(h/l-1),v[s])
                col[key,s,name]=combine(col[key,s,'k_7'],col[key,s,'k_5'],100/l,-100*h/l**2)
    return table,col


ref=(320,512,1)
hi=(640,512,1)
small=(320,128,1)
pairs,g=load()


def validate():
    expected={ref:12,hi:7,small:7,(320,256,1):5,(320,512,2):1}
    for key,count in expected.items():
        assert sum(k==key for k,_ in pairs)==count
    assert len(read('pairs'))==len(pairs)==sum(expected.values())
    for (key,name),row in pairs.items():
        a,b=[g[key,s,name] for s in 'AB']
        sa,sb=sd(a),sd(b)
        width=math.hypot(sa,sb)
        same(sa,row['sd_A'])
        same(sb,row['sd_B'])
        same(width,row['scatter'])
        delta=row['A']-row['B']
        same(delta,row['gap'])
        same(abs(delta)/width,row['ratio'])
        same(sd(combine(a,b)),row['same'])
        same(dot(a,b)/sa/sb,row['corr'])
        same(sd(combine(mag(a),mag(b))),row['phase_min'])
        same(sd(combine(mag(a),mag(b),1,1)),row['phase_max'])
        assert row['phase_min']<=row['same']+1.e-15<=row['phase_max']+2.e-15
    defects=read('defects')
    assert len({(grid(r),r['source']) for r in defects})==len(defects)==10
    for r in defects:
        key,s=grid(r),r['source']
        k,w=r['k'],1.125+r['rho']
        same(k*k,w*w-1-1/3.75**2+r['m']/3.75**4,2e-11)
        for name in ('k','m','rho','rhoq'):
            if (key,name) in pairs:
                same(r[name],pairs[key,name][s])
        for name in ('kdef','mdef','workdef'):
            if (key,s,name) in g:
                same(sd(g[key,s,name]),r[name+'_sd'])
        if 'junction_sd' in r:
            a,b,c=(g[key,s,name] for name in ('k','rho','m'))
            check=combine(combine(a,b,2*k,-2*w),c,1,-3.75**-4)
            same(sd(check),r['junction_sd'],1e-18)
            assert sd(check)<1.e-12
            same(dot(a,b)/sd(a)/sd(b),r['corr_k_rho'])
        if key==ref:
            assert abs(r['kdef'])<7e-7 and r['kdef_sd']<1.5e-7
            assert abs(r['mdef'])<8e-5 and r['mdef_sd']<1.4e-5
            assert abs(r['workdef'])<2e-10 and r['workdef_sd']<1.1e-9
        if key==hi:
            assert abs(r['kdef'])<9e-8 and r['kdef_sd']<2e-8
    print('Validated',len(pairs),'pair comparisons,',len(defects),'balances')
    for s in 'AB':
        a,b=g[ref,s,'k_5'],g[ref,s,'k_7']
        print(s,'within-history endpoint correlation',dot(a,b)/sd(a)/sd(b))
    for name in ('shape','m'):
        row=pairs[ref,name]
        if name=='shape':
            c=math.sqrt(2*sum((100+row[s])**2 for s in 'AB'))
        else:
            c=2*3.75**4*math.sqrt(sum(pairs[ref,'k'][s]**4+
                ((1.125+pairs[ref,'rho'][s])*pairs[ref,'rho'][s])**2 for s in 'AB'))
        ppm=math.sqrt(row['gap']**2-row['scatter']**2)/c*1e6
        print(name,'readout coefficient',c,'equal-width ppm',ppm,
              'ratio at 100 ppm',abs(row['gap'])/math.hypot(row['scatter'],1e-4*c))
    assert pairs[ref,'k_5']['gap']>0>pairs[ref,'k_7']['gap']
    for key in (ref,small,hi,(320,256,1)):
        assert 17.4<pairs[key,'shape']['ratio']<17.6 and .41<pairs[key,'k']['ratio']<.43


def differences():
    for dataset,targets,count in [('independent',('k','rho','m'),16),('ratio_uniform',('shape',),4)]:
        data=read(dataset)
        assert len(data)==count
        errors=[]
        for r in data:
            if r['cells']!=320 or r['epsilon']!=.0001:
                continue
            for name in targets:
                a=g[small,r['source'],name]
                v={'re':a[18],'im':a[19],'band':math.fsum(a[:128:2])}[r['case']]
                other=r['dpercent' if name=='shape' else name]
                errors.append(abs(v/other-1))
        assert len(errors)==(18 if count==16 else 4)
        assert max(errors)<(.01 if count==16 else .0013)
        print(dataset,'comparisons',len(errors),'maximum relative discrepancy',max(errors))


def threshold():
    histories=read('sensitivity')
    assert len(histories)==18
    for b,a in zip(histories[:9],histories[9:],strict=True):
        assert a['source']=='A' and b['source']=='B'
        for key in ('threshold_factor','seed_factor'):
            assert a[key]==b[key]
        assert -.072<a['shape']-b['shape']<-.064
        for r in (a,b):
            same(100*(r['late']/r['early']-1),r['shape'])
    scan=read('threshold')
    assert len(scan)==39
    for r in scan:
        same(100*(r['k4']/r['k35']-1),r['shape'])
        same(r['shape']-pairs[ref,'shape']['A'],r['residual'])
    brackets=[(a['factor'],b['factor']) for a,b in zip(scan,scan[1:-1]) if a['residual']*b['residual']<0]
    roots=read('matches')
    assert len(roots)==len(brackets)==2
    for r,(u,v) in zip(roots,brackets):
        assert r['lo']==u<r['factor']<v==r['hi']
        same(100*(r['k4']/r['k35']-1)-pairs[ref,'shape']['A'],r['residual'])
        assert abs(r['residual'])<1.e-8
    check=read('holdout')
    assert len(check)==6
    fits={(r['cells'],r['threshold_factor']):r for r in read('retune')}
    common={(r['cells'],r['threshold_factor']):r for r in read('common')}
    assert len(fits)==6 and len(common)==4
    for r in check:
        assert r['F_end']==0
        if r['factor']==1:
            for label,q in [('shape','shape'),('k375','k'),('m375','m'),('rhoq375','rhoq')]:
                same(r[label],pairs[ref,q][r['source']],1.e-9)
        else:
            row=(fits if r['source']=='B' else common)[320,r['factor']]
            for label in ('shape','k375','m375','rhoq375'):
                same(r[label],row[label],1.e-9)
    for key in (ref,hi):
        for r in roots:
            f=r['factor']
            b,a=fits[key[0],f],common[key[0],f]
            assert abs(b['shape']-pairs[key,'shape']['A'])<1e-4
            assert b['sd']>25*pairs[key,'shape']['sd_B']
            print(key[0],f,'shared threshold shape gap, width, ratio',a['shape']-b['shape'],
                  math.hypot(a['sd'],b['sd']),abs(a['shape']-b['shape'])/math.hypot(a['sd'],b['sd']))
    data=read('readout')
    assert len(data)==8
    for r in data:
        name=r['quantity']
        row=pairs[(r['cells'],512,1),name]
        same(r['B'],fits[r['cells'],r['threshold_factor']][name+'375'])
        print(r['cells'],r['threshold_factor'],name,'ratio',
              abs(row['A']-r['B'])/math.hypot(row['sd_A'],r['sd_B']))


if __name__=='__main__':
    validate()
    differences()
    threshold()

"""Build and verify all scalar-power tables with assertions enabled."""
import argparse
import csv
import json
from math import exp, isclose, pi
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Enable assertions")
sys.path.insert(0,str(HERE))
import drag, flat, history, inventory, match, newton, plot, power, retime, seedcost, stretch, surfaces
from history import History, MPL, HC, TARGET, RG

def table(name,rows,write):
    assert rows
    f=HERE/(name+'.csv')
    if write:
        with f.open('w') as stream:
            writer=csv.DictWriter(stream,list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with f.open() as stream:
        for got,ref in zip(rows,csv.DictReader(stream),strict=True):
            assert got.keys()==ref.keys()
            for key,value in got.items():
                text=ref[key]
                if isinstance(value,str):
                    assert text==value
                else:
                    floor=1e-8 if name=='stretch' and key=='phi_at_echo' else 0.
                    assert isclose(value,float(text),rel_tol=3e-6,abs_tol=floor),(name,key,value,text)
    print("Checked",name,len(rows),flush=True)

def label(row):
    return {key:row[key] for key in ('case','m','g','n')}

def calibrate(B,start,thermal):
    L=power.calibrate(B,start,thermal)
    out=power.evaluate(B,L,start,thermal)
    assert abs(out['As']/TARGET-1)<1e-7
    assert out['K']<.01 and out['initial_kL']<1
    info=inventory.resolve(history,match.line,B.row['case'],L)
    scale=info['M5L']
    assert info['retained_upper']<.9
    earliest=RG*.05/(out['K']**.5*match.line.a0*scale)
    assert earliest>1.
    return label(B.row)|out|info|dict(bounce_pivot_ratio_lower=earliest)

def checks(B):
    length={.03:{.01:1.e-8},.02:{.01:4.02e-31,.03:7.46e-31,.1:1.69e-30,.3:3.175e-30}}[B.m][B.g]
    fast=power.kernel(B,length)
    tight=power.kernel(B,length,strict=True)
    forward=newton.check(B,length)
    late=power.kernel(B,length,stop=0.)
    for key in forward:
        assert abs(tight[key]/forward[key]-1)<1e-8,(key,tight,forward)
        assert abs(fast[key]/tight[key]-1)<1e-6
    for thermal in (False,True):
        assert abs(power.total(late,thermal)/power.total(tight,thermal)-1)<3e-6
    # Local conservation and constant adiabatic mode.
    z,u,w,_=B.state(B.clock(B.logk(length),1.))
    flat.response(z,u,w,.5,B.m,B.g)
    err,R,Z=flat.check(z,u,w,B.m,B.g)
    assert err<1.e-8 and abs(R-1)+abs(Z-1)<1.e-12
    return label(B.row)|dict(L_m=length,**forward,early=power.total(tight),late=power.total(late))

def benchmark():
    rows=[]
    for g in (.0,.01,.3):
        for x in (1.,5.,30.):
            inf,exact,ode=flat.desitter(.1335649977715463,g,x)
            assert abs(ode-exact)<1e-9
            if g==0:
                assert abs(inf-pi/6)<1.e-12
            rows.append(dict(g=g,start=x,infinite=inf,integral=exact,ode=ode))
    return rows

def standard(rows,write):
    summaries,tests,original,calibration,stability=[],[],[],[],[]
    rates=[]
    for row in rows:
        m,g,n=row['m'],row['g'],row['n']
        B=History(row)
        summaries.append(B.summary())
        primary=row['case']=='0-16384' and n==7
        if primary:
            tests.append(checks(B))
        if m==.03:
            for L in (1e-8,B.length(.01)):
                # At n=7 the highest-curvature example has only 2.85 Hubble frequencies at match.
                start=2 if L<1.e-10 else 5
                for thermal in (False,True):
                    val=power.evaluate(B,L,start,thermal)
                    assert val['As']<1.e-34
                    original.append(label(row)|val)
                    if primary and not thermal:
                        rates.append(drag.test(B,val))
        else:
            starts=[3.,5.,7.] if primary else [5.]
            for start in starts:
                for thermal in (False,True):
                    val=calibrate(B,start,thermal)
                    calibration.append(val)
                    if primary and start==5:
                        rates.append(drag.test(B,val))
                        at=power.evaluate(B,val['L_m'],start,thermal,.05,True)
                        assert abs(at['ns']-val['ns'])<2.e-6
                        for other in [3.,7.,15.]:
                            trial=power.evaluate(B,val['L_m'],other,thermal)
                            stability.append(label(row)|trial)
        print('Calculated',label(row),flush=True)
    for name,values in [('history',summaries),('original',original),('calibration',calibration),
                        ('sensitivity',stability),('gauge',tests),('drag',rates)]:
        table(name,values,write)
    with (HERE/'chart.json').open('w') if write else (HERE/'chart.json').open() as file:
        values=plot.chart(calibration,match.line)
        if write:
            json.dump(values,file,separators=(',',':'))
            file.write('\n')
        else:
            reference=json.load(file)
            assert values['beta']==reference['beta']
            for v,r in zip(values['models'],reference['models'],strict=True):
                for key in v:
                    assert flat.np.allclose(v[key],r[key],rtol=3e-6,atol=0)
    return calibration

def changed(rows,write):
    result=[]
    for row in rows:
        if row['n']!=7:
            continue
        B=History(row)
        L=power.calibrate(B)
        data=power.evaluate(B,L)
        s=row['stretch']
        p=inventory.pulse(match.line,row['case'])
        W=(MPL*L/HC)**(2/3)
        fraction=inventory.fraction(p,W*s,128)
        assert .90<fraction<=1 and abs(fraction-inventory.fraction(p,W*s,192))<1e-9
        result.append(label(row)|dict(stretch=s,retained=fraction,W=W,
                    after_match=B.log_end-history.log(row['a']))|data)
        print('Calculated retimed pulse',s,row['case'],flush=True)
    table('joint',result,write)

def run(write):
    table('benchmark',benchmark(),write)
    thresholds=[]
    for case in match.CASES:
        thresholds.extend(inventory.thresholds(history,match.line,case))
    table('thresholds',thresholds,write)
    bounds,trial=stretch.calculate(match.descent)
    table('stretch_bounds',bounds,write)
    table('stretch',trial,write)
    matches=match.run()
    table('match',matches,write)
    calibration=standard(matches,write)
    table('seedcost',seedcost.run(matches),write)
    more=retime.run()
    table('retimed',more,write)
    changed(more,write)
    controls, expanded=surfaces.launch()
    table('launch',controls,write)
    table('surfaces',surfaces.compare(matches,calibration,expanded),write)
    print("All sixteen tables and the chart checked.",flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='replace numerical tables')
    run(parser.parse_args().write)

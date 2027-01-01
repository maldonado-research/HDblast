"""Check the conditional opening-radius interval using twelfth powers."""
import csv
from fractions import Fraction as Q
from pathlib import Path
from math import isclose, exp, pi

def check():
    # The rational enclosures in bound.py supply bounds on pi, W and s^2.
    ell=Q('4244281.461733577')
    g=Q('106.75')
    unit=Q('1.973269804e-16')/Q('3.0856775814913673e22')/(Q('2.72548')*Q('8.617333262e-14'))
    hubble=Q('299792.458')/70
    low12=(hubble**2*1000)**6
    high12=10**12*ell**8
    def radius12(Ra, D, rw, pi):
        return (Ra*unit)**12*(D*g*11/43)**4*(180*ell**2*rw/(pi*pi*g))**3
    def guarantee(lo,hi,dmin,dmax):
        assert radius12(Q(lo)*10**27,Q(dmin),Q('.00826')*Q('.99022'),Q('3.14160'))>low12
        assert radius12(Q(hi)*10**27,Q(dmax),Q('12.9')**2*(Q('.0001')+Q('1e-52'))/2,
                        Q('3.14159'))<high12
    guarantee('4.15','7.99','1','1')
    guarantee('4.34','7.71','1','1.11')
    guarantee('5.25','5.26','1','3.50')
    guarantee('4.34','4.35','1','6.20')
    with Path(__file__).with_name('scan.csv').open(newline='') as stream:
        sample=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
    yes=[]
    for r in sample:
        assert isclose(r['mark_R']*(r['W']*r['mark_r'])**.25,
                       2*exp(r['cut_N'])*r['cut_r']**.25,rel_tol=1e-12)
        today = (r["mark_R"]*(r["W"]*r["mark_r"]*180*float(ell)**2/(pi*pi*float(g)))**.25
                 *(float(g)*11/43)**(1/3)*float(unit))
        assert isclose(r["chi"],today/(10*float(ell)**(2/3)),rel_tol=1e-12)
        assert isclose(r['K']*r['chi']**2,(float(hubble)/(10*float(ell)**(2/3)))**2,rel_tol=1e-12)
        ok=(r['gain']>60 and min(r['share'],r['W'])>.99 and r['K']<.001 and r['chi']<1)
        assert ok==r['all_five']
        if ok:
            yes.append((r['d'],r['gamma']))
            assert r['d']>=.035 and 4.34e27<=r['mark_R']<=7.71e27
            assert r['mark_U']<=4.5e-7 and 0<=r['mark_e']<=1e-9 and .00826<=r['mark_r']<=.00827
            if r['gamma']==12 and r['d']==.036:
                assert 5.25e27<=r['mark_R']<=5.26e27
            if r['gamma']==12 and r['d']==.0365:
                assert 4.34e27<=r['mark_R']<=4.35e27
            print(r['d'],r['gamma'],r['mark_R'],r['chi']**-3)
    assert len(sample)==len({(r['d'],r['gamma']) for r in sample})==19
    assert len(yes)==7 and sum(g==12 for d,g in yes)==4

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()

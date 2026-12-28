"""Regenerate the degree-five preparation scan and the larger-angle tests."""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from finite import run
from two_radii import compare

if not __debug__:
    raise SystemExit('Enable assertions')


def scan(solve=run):
    rows=[]
    for n in (160,320):
        for k in (0,200):
            for j in range(12):
                seed=10.**(-12+j*.5 if j<9 else j-16)
                end=.50 if j<9 else .42
                radii=[4.,4.5,4.6] if j<9 else [4.]
                a,b=[solve(n,k,eta,seed,end,5) for eta in (0.,.05)]
                assert min(a[-1,2],b[-1,2])>max(radii)
                err=max(np.max(abs(h[:,10])) for h in (a,b))
                assert err<6.e-5
                for h in (a,b):
                    assert np.all(np.diff(h[:,2])>0) and min(h[:,6])>0 and min(h[:,7])>0
                two=compare(b,n,k,5,seed,.05)
                vals=[CubicSpline(h[:,2],h[:,3])(radii) for h in (a,b)]
                percent=100*(vals[1]/vals[0]-1)
                for radius,x,y,pct in zip(radii,*vals,percent):
                    rows.append([n,k,seed,end,radius,x,y,pct,err,two[5],two[7]])
                print('Cells, k, angle, changes (%)',n,k,seed,percent,flush=True)
    return rows


def check(rows,write=False):
    p=root/'scan.csv'
    if write:
        np.savetxt(p,rows,fmt='%.14g',delimiter=',',
                   header='cells,k,seed,end,radius,rho_control,rho_echo,percent,max_wall_mass_error,rho3_echo,ratio4_over_3_echo',comments='')
    reference=np.loadtxt(p,delimiter=',',skiprows=1)
    assert reference.shape==(120,11)
    assert np.allclose(rows,reference,rtol=2.e-6,atol=1.e-9)
    print('Matched 120 rows')


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--write'])
    check(scan(),'--write' in sys.argv)

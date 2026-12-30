"""Extract wall derivatives and three independent checks of the normal derivative."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline
import radial

def records(folder, grids=('pilot','mesh')):
    for grid in grids:
        for case in ('disabled','centered','offset'):
            name=grid+'_'+case
            file=folder/(name+'_fields.npz')
            data=radial.samples(file)
            with np.load(file) as z:
                d,V,N,phi=[z[key] for key in ('d','v','n','trace')]
            R,k,rho,tau,p=d[:,[0,1,2,5,30]].T
            keep=(R>=4)&(R<=4.75)
            dv=-20*N-3*k[:,None]*V-(64+radial.ELL[None,:]/R[:,None]**2)*phi
            dn=CubicSpline(tau,N)(tau,1)
            block=np.column_stack([R,tau,k,rho,p,phi,V,N,dv,dn])[keep]
            assert np.array_equal(block[:,0],data['R'])
            slopes=np.column_stack([data[key] for key in ('s_n','s_n4','s_ortho')])
            for row in np.column_stack([block,slopes]):
                yield [name,*[format(x,'.17g') for x in row]]

def header():
    names=['run','R','tau','k','rho','pressure']
    for q in ['phi','v','n','dv','dn']:
        names.extend(q+str(i) for i in range(4))
    return names+['radial6','radial4','shifted4']


if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Use python3 -B jets.py PROFILES OUTPUT.csv")
    rows=list(records(Path(sys.argv[1])))
    assert len(rows)==5732
    with Path(sys.argv[2]).open('w',newline='') as output:
        writer=csv.writer(output,lineterminator='\n')
        writer.writerow(header())
        writer.writerows(rows)
    print('Wrote',len(rows),'records')

"""Compare pressure inferred from the wall to normal stress. Requires saved profiles."""
from pathlib import Path
import csv
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from primal import Gap


def diagnostics(path, tag, case):
    solution = Gap(path/(tag+'_'+case+'_gap.npz'))
    times=solution.data.x
    data=solution.data(times)
    radii=data[:,0]
    inside=(radii>=4.)&(radii<=4.75)
    third=data[:,30]
    for _ in range(3):
        third=np.gradient(third,times)
    peak=np.argmax(np.where(inside,abs(third),-1.))
    for R in (4.,4.125,4.375,4.5,4.625,4.75):
        t=solution.t_of_R(R).item()
        row=solution.data(t)
        k,rho,m,p=row[1],row[2],row[3],row[30]
        kdot=solution.data(t,1)[1]
        sigma=1.125+rho
        M=1+k*k+1/R**2-sigma**2
        assert abs(M-m/R**4)<1.e-10
        P=(1/R**2-2*M-3*sigma*(rho+p)-kdot)/2
        A=solution.reference(t)[1]
        yield dict(grid=tag,case=case,R=R,k=k,kdot=kdot,rho=rho,p=p,
                   Pwall=P,Pbulk=row[29],E=(row[35]+row[36])/2-row[29],j=row[28],
                   Astress=A,Ametric=solution.curvature(t),
                   peakR=radii[peak],elapsed=times[peak]-t)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit('python3 -IB pressure.py PROFILE_DIRECTORY')
    writer=None
    for tag in ('pilot','mesh'):
        for case in ('centered','disabled','offset'):
            for row in diagnostics(Path(sys.argv[1]),tag,case):
                if writer is None:
                    writer=csv.DictWriter(sys.stdout,fieldnames=list(row),lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)

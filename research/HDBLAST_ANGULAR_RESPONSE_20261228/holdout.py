"""Independent uniform-grid check of two sign switches in the less resistant material."""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0,str(Path(__file__).resolve().parent))
from finite_uniform import evolve, Material

if not __debug__:
    raise SystemExit('Enable assertions')
law=Material()
for seed,stop,switch,radius in [(1.e-5,.42,.21,4.),(10.**(-9.5),.50,.35,4.5)]:
    density=[]
    for eta in (0.,.05):
        h=evolve(law,320,0,eta,seed,stop,.000025,5,switch)
        t,z,dz,s,R,rho,defect,wr,mom,mass,U,pc,radial,load=h
        assert np.max(abs(mass))<2.e-5 and min(U)>0 and min(pc)>0
        assert R[0]<radius<R[-1] and min(np.diff(R))>0
        density.append(float(CubicSpline(R,rho)(radius)))
        print(seed,eta,len(t),R[-1],density[-1],max(abs(mass)),flush=True)
    pct=100*(density[1]/density[0]-1)
    print('Uniform response at',radius,'in percent',pct,flush=True)
    if radius==4:
        assert pct>0
    else:
        assert -.06<pct<-.04

# Coarser grid for the principal example in the comparison table.
from finite_uniform import verify
control,echo=[verify(law,160,0,eta,1.e-8)[2] for eta in (0.,.05)]
result=100*(echo/control-1)
print('Uniform 160 response at 4.5 in percent',result,flush=True)
assert -.132 < result < -.128

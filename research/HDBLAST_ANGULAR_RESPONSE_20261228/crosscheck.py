"""Independent uniform-grid evolution. Checks selected endpoints and paired signs."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import uniform
import finite_uniform
from source import Material

if not __debug__:
    raise SystemExit("Use assertions")

law=Material()
uniform.verify(law,160,200,.05,degree=7)
for spring in (0,200):
    linear=[]
    for eta in (0.,.05):
        growth,velocity,error=uniform.verify(law,320,spring,eta)
        linear.append(growth)
    assert np.allclose(linear,([9.048e11,8.271e11] if not spring else [1.032446,1.039175]),rtol=.0004)
    for seed in (1.e-8,1.e-12):
        both=[finite_uniform.verify(law,320,spring,eta,seed) for eta in (0.,.05)]
        response=100*(both[1][2]/both[0][2]-1)
        expected=-.035 if spring else (-.1277 if seed==1.e-8 else .3143)
        print('Degree 5, k, seed, relative change in percent at R=4.5',spring,seed,response,flush=True)
        assert abs(response-expected)<.001
        if not spring and seed==1.e-12:
            assert .50<both[0][0]<.51
print('Uniform grid comparisons passed')

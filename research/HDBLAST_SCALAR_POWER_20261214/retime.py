"""A family of incident and response laws with common time dilation."""
from functools import lru_cache
from math import sqrt
import numpy as np
import match

@lru_cache(None)
def scaled(factor):
    model=match.descent.load('afterturn').archive()
    port=model.port
    model.port=lambda p:port(p/factor)/sqrt(factor)
    model.Z=1/factor
    model.D*=factor
    for data in model.inputs.values():
        data['incident']=[(t*factor,j/sqrt(factor)) for t,j in data['incident']]

    @lru_cache(None)
    def pulse(case,fine):
        d=model.inputs[case]
        y=(0.,d["first_state"][1],0.,0.,0.,d["crossings"]["contact"]["mass"],0.,0.,0.)
        states,drives=[y],[0.]
        for (t,i),(end,j) in zip(d['incident'],d['incident'][1:]):
            h=end-t
            if fine:
                h*=.5
                mid=(i+j)*.5
                y=model.step(y,h,i,mid)
                states.append(y)
                drives.append(mid)
                i=mid
            y=model.step(y,h,i,j)
            states.append(y)
            drives.append(j)
        a=np.array(states).T
        assert max(a[1])<0 and max(a[2])<model.D and a[7,-1]<.2
        return a,np.array(drives)
    model.pulse=pulse
    return model

def run():
    rows=[]
    for case in match.CASES:
        for s,g in [(4,.3),(6,.1),(8,.3)]:
            model=scaled(s)
            a=match.track(case,.02,g,False,model)
            b=match.track(case,.02,g,True,model)
            for coarse,fine in zip(a,b,strict=True):
                for k in ['p','u','H','channel','fluid','d','a']:
                    assert abs(coarse[k]/fine[k]-1)<2.e-6,(coarse,fine)
                rows.append(fine|dict(stretch=s))
            print('Tested joint change',case,s,g,flush=True)
    return rows

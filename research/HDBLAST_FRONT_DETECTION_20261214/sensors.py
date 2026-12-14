"""Box response, fixed-level crossings and full-profile shifts."""
from math import exp
import numpy as np
from scipy.interpolate import CubicSpline
import csv
from scipy.special import ndtri

GRIDS=(480,960,1920)
LEVELS=(.001,.00001,.0000001)
BOX=40

def rays(w,line,case,R,archived=True):
    opt=w.load('slopes',w.p.PAST)
    nodes=np.linspace(-.001,.107,1025)
    geo=CubicSpline(nodes,w.p.bg.background(line,case,R,nodes,geometry=True),extrapolate=False)
    def reach(e,f):
        lam=.5*geo(e)[3]*(f-e)
        for _ in range(8):
            v,_=opt.propagate(geo,e,f,lam,False)
            if abs(v[0])<1e-16:
                break
            lam-=v[0]/(exp(v[1])*v[3])
        else:
            raise AssertionError('shooting failed')
        assert lam>0 and v[1]<0 and v[3]>0
        return v[2]
    gaps=[reach(0,f)-reach(.030,f)-.03000000214 for f in w.CLOCK]
    if not archived:
        return gaps
    with (w.PRIOR/'order.csv').open() as f:
        matches=[d for d in csv.DictReader(f) if d['case']==case and float(d['R_min'])<=R<=float(d['R_max'])]
    assert len(matches)==2
    for name,gap in zip(('first','last'),gaps):
        assert all(float(d[name+'_min'])<=gap*1e15<=float(d[name+'_max']) for d in matches)
    assert gaps[0]<0<gaps[1]
    return gaps

def scale(design,states,M,p,m):
    a,t=states[0][:,0],states[2]
    return np.array([design.normalization(p,m,t[i:]-t[i],a[i:]) for i in (0,5*M//8)])

def smooth(v,b):
    if b==0:
        return v.copy()
    weights=np.ones(2*b+1)/(2*b)
    weights[0]*=.5
    weights[-1]*=.5
    return np.convolve(v,weights,mode='valid')

def crossing(w,v,b,level):
    y=smooth(v,b)
    i=int(np.argmax(y>=level))
    assert i>0 and y[i-1]<level<=y[i]
    return w.OFFSET[b+i-1]+w.STEP*(level-y[i-1])/(y[i]-y[i-1])

def observe(w,data,case,R,p,m,M,gaps):
    rows=[]
    for j,f in enumerate(w.CLOCK):
        for box in (0,BOX):
            for lev in LEVELS:
                a,b=[crossing(w,v,box,lev) for v in data[:,j]]
                gap=b-a-2.14e-9
                assert gap<0
                rows.append(dict(case=case,R=R,p=p,m=m,clock=f,M=M,
                                 half_width=w.STEP*box,level=lev,first_lag=a,second_lag=b,
                                 gap=gap,geometric_gap=gaps[j]))
    return rows

def readings(w,v,shift=0.):
    # Shift the pulse outward. In a fixed pixel the original lag increases.
    # Integrate the piecewise linear signal exactly across the shifted box.
    h=w.STEP
    assert abs(shift)<h
    idx=np.arange(80,len(v)-80,10)
    center=smooth(v,BOX)[idx-BOX]
    def change(i):
        slope=(v[i+1]-v[i])/h if shift>=0 else (v[i]-v[i-1])/h
        return shift*(v[i]+shift*slope/2)
    return center+(change(idx+BOX)-change(idx-BOX))/(2*BOX*h)

def unit(v):
    return v/np.linalg.norm(v)

def benchmark(w,case,R,p,m,data,gaps):
    rows=[]
    for j,f in enumerate(w.CLOCK):
        def stack(k,flip):
            out=[]
            for i in [0,1]:
                delta=(2*i-1)*gaps[j] if flip else 0.
                out.append(unit(readings(w,data[k][i,j],delta)))
            return np.concatenate(out)/np.sqrt(2)
        profiles=[stack(k,False) for k in range(3)]
        distances=[np.linalg.norm(v-stack(k,True)) for k,v in enumerate(profiles)]
        direct=profiles[2]
        rival=stack(2,True)
        d=distances[2]
        contrast=(direct-rival)/d
        change=direct-profiles[1]
        proj=contrast@change
        assert 1e-8<d<1e-3
        rows.append(dict(case=case,R=R,p=p,m=m,clock=f,geometric_gap=gaps[j],
                         pixels=len(contrast)//2,dist480=distances[0],dist960=distances[1],dist1920=d,
                         snr95=2*ndtri(.95)/d,robust_radius=d/2,
                         mesh_change=np.linalg.norm(change),projected_change=proj,
                         projected_ratio=abs(proj)/(d/2)))
    return rows

def evaluate(w,design,line,step,periodic):
    spectral=w.load("spectral")
    comparisons=[]
    detections=[]; stats=[]; norms=[]; snapshots=[]
    filt=w.load("filter_test")
    filters=[]
    for case in ('0-16384','1-16384'):
        for R in (-.3,.3):
            gaps=rays(w,line,case,R)
            states=w.grid(line,case,R,1920)
            for p,m in w.FAMILIES:
                Q=scale(design,states,1920,p,m)
                alt=scale(design,[v[::2] for v in states],960,p,m)
                assert max(abs(alt/Q-1))<1e-10
                norms.append(dict(case=case,R=R,p=p,m=m,Q_first=Q[0],Q_second=Q[1]))
                values=[]
                for M in GRIDS:
                    state=w.grid(line,case,R,M) if M!=1920 else states
                    H=np.stack([w.snapshots(step,state,M,p,m,start) for start in (0,1)])
                    v=np.linalg.norm(H,axis=-1)*Q[:,None,None]
                    values.append(v)
                    detections.extend(observe(w,v,case,R,p,m,M,gaps))
                    if M==1920 and case=='0-16384' and R<0:
                        for k,x in enumerate(w.OFFSET):
                            snapshots.append(dict(p=p,lag=x,first_036=v[0,0,k],
                                                  second_036=v[1,0,k],first_096=v[0,1,k],second_096=v[1,1,k]))
                stats.extend(benchmark(w,case,R,p,m,values,gaps))
                all_values=dict(zip(('480','960','1920'),values))
                for M,ratio in [(640,100),(480,102),(640,102),(960,102),(1440,100),(1440,102)]:
                    state=w.grid(line,case,R,M)
                    H=np.stack([w.snapshots(step,state,M,p,m,start,ratio) for start in (0,1)])
                    key=str(M)+('b' if ratio==102 else '')
                    all_values[key]=np.linalg.norm(H,axis=-1)*Q[:,None,None]
                filters.extend(filt.run(w,readings,unit,case,R,p,m,all_values,gaps))
                if (case,R) in spectral.CASES:
                    comparisons.extend(spectral.test(w,readings,unit,periodic,line,case,R,p,m,all_values,gaps))
                print('Checked',case,R,p,flush=True)
    return dict(detector=detections,filter_scores=filters,shift=stats,calibration=norms,
                snapshots=snapshots,spectral=comparisons)

def new_cases(w,line,step):
    # The five shared changes were chosen on the development comparisons.
    # Calibrate each known background anew. Keep the recipe fixed.
    filt=w.load('filter_test')
    rows=[]
    for case in ('0-16384','1-16384'):
        for R in (-.125,.125):
            gaps=rays(w,line,case,R,archived=False)
            for p,m in w.FAMILIES:
                values={}
                for M in (480,640,960,1280):
                    state=w.grid(line,case,R,M)
                    for ratio in ((100,102) if M!=1280 else (101,)):
                        H=np.stack([w.snapshots(step,state,M,p,m,start,ratio) for start in (0,1)])
                        key=str(M)+{100:'',102:'b',101:'c'}[ratio]
                        values[key]=np.linalg.norm(H,axis=-1)
                records=filt.run(w,readings,unit,case,R,p,m,values,gaps)
                for row in records:
                    row['geometric_gap']=gaps[w.CLOCK.index(row['clock'])]
                    rows.append(row)
                print('Additional grid',case,R,p,flush=True)
    return rows

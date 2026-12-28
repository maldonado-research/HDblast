"""Replay angular data. Default rechecks 320 cells. --full checks all grids and tables."""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import finite
import evolve

if not __debug__:
    raise SystemExit("Enable assertions")

radii=np.arange(400,481)/100
cases=[(0,1.e-8,5),(200,1.e-8,5),(0,1.e-12,5),(0,1.e-12,4)]
labels=['A','B','small5','small4']


def compare(a,b):
    def at(h,col,x):
        assert np.all(np.diff(h[:,col])>0)
        return CubicSpline(h[:,col],h[:,3],extrapolate=False)(x)
    clock=CubicSpline(a[:,2],a[:,9],extrapolate=False)(radii)
    curves=np.column_stack([at(a,2,radii),at(b,2,radii),clock,at(a,9,clock),at(b,9,clock)])
    assert np.all(np.isfinite(curves)) and np.min(curves)>0
    return curves


def tables(grids,linear=evolve.run,nonlinear=finite.run):
    by_age={'age':np.arange(261)/500}
    histories={'age':np.arange(501)/1000}
    by_radius={'radius':radii}
    modes=[]
    summary=[]
    early=[]
    for n in grids:
        for k in (0,200):
            for r in (0,1):
                eta=.05*r
                a=linear(n,k,eta)
                assert np.max(abs(a[:,12]-1))<1.e-7 and max(a[:,-1])<1.e-10
                assert a[110,1]>0>a[112,1] and np.all(np.diff(a[:,1])<0)
                hit=np.interp(0,-a[:,1],a[:,0])
                assert np.allclose(a[:,0],by_age['age'])
                for i in range(4):
                    z=a[:,4+2*i]
                    modes.append([n,k,eta,i+3,hit,z[75],z[110],z[-1],a[-1,5+2*i],
                                  np.max(abs(a[:76,40+i])),np.max(abs(a[:,40+i]))])
                    if n==640:
                        by_age[f'k{k}_r{r}_l{i+3}']=z
                print('Linear',n,k,eta,'arrival, degree 3 at age 0.52',hit,a[-1,4],flush=True)
                if n<=320:
                    y=nonlinear(n,k,eta,.001,.23,5)
                    early.append([n,k,eta,*y[220,1:6]])
                    assert (y[220,4]>.34 if k==0 else y[220,4]<.0011)
        for label,(k,seed,d) in zip(labels,cases):
            end=.50 if seed==1.e-8 else .52
            for refine in ([1,2] if n==320 and label=='A' else [1]):
                a,b=[nonlinear(n,k,r,seed,end,d,refine) for r in (0.,.05)]
                v=compare(a,b)
                pct=100*(v[50,1]/v[50,0]-1)
                timed=100*(v[50,4]/v[50,3]-1)
                print('Finite',n,label,refine,'percent at 4.5 and matched age',pct,timed,flush=True)
                assert abs(pct-{'A':-.128,'B':-.035,'small5':.314,'small4':.314}[label])<.004
                assert pct*timed>0
                for r,h in enumerate((a,b)):
                    assert h.shape==(round(1000*end)+1,16) and np.all(np.isfinite(h))
                    assert min(h[:,6])>.45 and min(h[:,7])>1.e-5
                    assert np.all(np.max(abs(h[:,10:15]),axis=0)<[6.e-5,3.e-6,6.e-7,2.e-6,1.e-9])
                    summary.append([n,refine,k,seed,d,.05*r,end,*finite.summary(h),pct,timed])
                    if n==640:
                        histories[f'{label}_r{r}']=h[:501,4]
                if n==640:
                    for j,name in enumerate(['control','echo','tau','control_at_tau','echo_at_tau']):
                        by_radius[f'{label}_{name}']=v[:,j]
    out={'linear.csv':('cells,k,eta,degree,first_return,z_015,z_022,z_052,velocity_seed_052,paired_error_015,paired_error_all',modes),
         'grids.csv':('cells,refinement,k,seed,degree,eta,end,angle_end,max_abs_angle,s_end,rho_45,min_U,min_clock_speed,wall_mass_error,source_mass_error,energy_error,charge_error,wall_energy_error,response_percent,timed_percent',summary),
         'early.csv':('cells,k,eta,s_022,R_022,rho_022,angle_022,angular_speed_022',early)}
    if 640 in grids:
        for name,tbl in [('growth',by_age),('orientation',histories),('receiver',by_radius)]:
            out[name+'.csv']=(','.join(tbl),np.column_stack(list(tbl.values())))
    return out


def check(out,write=False,full=True):
    for name,(header,values) in out.items():
        path=root/name
        if write:
            assert full
            np.savetxt(path,values,fmt='%.14g',delimiter=',',header=header,comments='')
        assert path.read_text().splitlines()[0]==header
        ref=np.loadtxt(path,delimiter=',',skiprows=1)
        if not full:
            ref=ref[ref[:,0]==320]
        actual=np.array(values)
        assert actual.shape==ref.shape
        # Paired flux errors can lose all significant digits in amplified runs.
        if name=='linear.csv':
            assert np.all(np.isfinite(actual[:,-2:]))
            actual,ref=actual[:,:-2],ref[:,:-2]
        assert np.allclose(actual,ref,rtol=2.e-6,atol=1.e-10),name
        print('Matched',name,ref.shape[0],'rows',flush=True)


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--full'],['--full','--write'])
    full='--full' in sys.argv
    check(tables([160,320,640] if full else [320]),'--write' in sys.argv,full)

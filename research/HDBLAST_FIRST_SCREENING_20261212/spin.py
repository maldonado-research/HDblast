"""Independent two-spin propagation on two prescribed, responding fields."""
import json
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline, PPoly
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
OFFSETS=(-12000,-4000,0,4000,12000)
ZS=(0.,.5,1.,2.)
SIGNS=(-1,1)


def check(test,why):
    if not test:
        raise ArithmeticError(why)


def get_fields(model,exe,half=False):
    # Pack disjoint windows onto one spline for vectorized evaluation.
    times,values,slopes,pots=[],[],[],[]
    main=[]
    for pulse in range(2):
        key=f'fresh{pulse}-16384'
        case=model['cases']()[key]
        if half:
            case['step']/=2
        arr,audit=model['run'](exe,**case)
        peak=model['stats'](arr,audit,case)['peak']['s']
        main.append(float(peak))
        c=dict(zip(model['LABELS'],arr.T,strict=True))
        ix=abs(c['s']-peak)<13000
        a=c['a'][ix]/c['a'][0]
        times.append(c['s'][ix]-peak+pulse*26500)
        values.append(np.column_stack((c['electric'][ix],a)))
        slopes.append(np.column_stack((c['slope'][ix],a*c['H'][ix]/model['RATE'])))
        pots.append(c['potential'][ix])
        check(np.min(c['electric'][ix])>.015 and np.all(c['y2'][ix]==0),
              'positive single-axis window')
    t=np.concatenate(times)
    f=np.concatenate(values)
    fields=CubicHermiteSpline(t,f,np.concatenate(slopes),extrapolate=False)
    recorded=CubicHermiteSpline(t,np.concatenate(pots),f[:,0]*f[:,1])
    # Integrate E(s) alpha(s) analytically on each spline interval.
    coeff=np.zeros((7,len(t)-1))
    for i in range(4):
        for j in range(4):
            coeff[i+j]+=fields.c[i,:,0]*fields.c[j,:,1]
    A=PPoly(coeff,t).antiderivative()
    centers=np.array([dt+p*26500 for p in range(2) for dt in OFFSETS])
    mismatch=0.
    for sc in centers:
        near=t[abs(t-sc)<400]
        mismatch=max(mismatch,np.max(abs(A(near)-A(sc)-recorded(near)+recorded(sc))))
    return fields,A,centers,main,recorded(centers),float(mismatch)


def endpoint(b,field,l,sign,mu):
    # n, first order and second order approximants to the transported
    # positive Bloch vector. The sign of precession is fixed by i psi'=H psi.
    (e,a),(es,as_),(ess,ass)=field
    y=e*a*a
    v=e*a
    vs=es*a+e*as_
    yb=(es*a*a+2*e*a*as_)/v
    ab=as_/v
    abb=(ass-as_*vs/v)/v**2
    def vector(x,m,z):
        return np.stack(np.broadcast_arrays(x,sign*mu*m[:,None],z),axis=-1)
    h=vector(l,a,b)
    hb=vector(0.,ab,1.)
    hbb=vector(0.,abb,0.)
    def dot(x,z):
        return np.sum(x*z,axis=-1,keepdims=True)
    w=np.sqrt(dot(h,h))
    n=h/w
    wb=dot(hb,n)
    nb=(hb-wb*n)/w
    c=y[:,None,None]/(2*w)
    first=-c*np.cross(n,nb)
    second=-c**2*((hbb-n*dot(n,hbb))/w+((yb/y)[:,None,None]-3*wb/w)*nb)
    second-=.5*dot(first,first)*n
    axes=np.stack((n,n+first,n+first+second))
    axes/=np.sqrt(dot(axes,axes))
    # Entry negative, exit positive. Both have positive z polarization.
    x,y,z=np.moveaxis(np.sign(b)*axes,-1,0)
    return np.stack((1+z,x+1j*y))/np.sqrt(2*(1+z))


def propagate(data,mu,cut,rtol,frozen=False):
    fields,A,sc,_,_,_=data
    e0,a0=fields(sc).T
    y0=e0*a0*a0
    z=np.repeat(ZS,2)
    signs=np.tile(SIGNS,len(ZS))
    l=np.sqrt(y0[:,None]*z[None,:]/np.pi)
    lcfa=np.exp(-np.pi*mu**2/e0[:,None]-z[None,:])
    def at(offset):
        if frozen:
            return [(e0,a0)]+[(0*e0,0*a0)]*2
        return [fields(sc+offset,j).T for j in range(3)]
    def edges(b):
        if frozen:
            return b/(e0*a0)
        return np.array([brentq(lambda x:A(s+x)-A(s)-b,-400.,400.) for s in sc])
    start,stop=edges(-cut),edges(cut)
    check(max(abs(start))<400 and max(abs(stop))<400,'within smooth windows')
    negative=endpoint(-cut,at(start),l,signs,mu)
    positive=endpoint(cut,at(stop),l,signs,mu)
    # Solve for the first column of each SU(2) propagator. Its conjugate
    # orthogonal column fixes propagation for any incident spinor.
    count=len(sc)
    init=np.r_[start,np.ones(l.size),np.zeros(l.size)].astype(complex)
    def rhs(b,state):
        if frozen:
            e,a=e0,a0
        else:
            e,a=fields(sc+state[:count].real).T
        u,v=state[count:].reshape(2,*l.shape)
        w=l+1j*mu*a[:,None]*signs
        fac=(-1j/(e*a*a))[:,None]
        out=np.empty_like(state)
        out[:count]=1./(e*a)
        du,dv=out[count:].reshape(2,*l.shape)
        du[:]=fac*(b*u+w.conj()*v)
        dv[:]=fac*(w*u-b*v)
        return out
    sol=solve_ivp(rhs,(-cut,cut),init,method='DOP853',t_eval=[cut],
                  rtol=rtol,atol=rtol*.02)
    check(sol.success,'mode transport')
    end=sol.y[:,-1]
    u,v=end[count:].reshape(2,*l.shape)
    drift=np.max(abs(abs(u)**2+abs(v)**2-1))
    time_error=np.max(abs(end[:count]-stop))
    up=u*negative[0]-v.conj()*negative[1]
    down=v*negative[0]+u.conj()*negative[1]
    prob=abs(positive[0].conj()*up+positive[1].conj()*down)**2
    check(np.all((0<prob)&(prob<=1)),'probability bounds')
    return prob,lcfa,dict(norm_defect=float(drift),clock_error=float(time_error),
                           max_relative=[float(np.max(abs(p/lcfa-1))) for p in prob])


def compute(model,exe):
    data=get_fields(model,exe)
    mu=model['MU']
    fields,A,sc,peaks,center_A,mismatch=data
    ev,alpha=fields(sc).T
    ctl={}
    main,F,ctl['main']=propagate(data,mu,4.,2.e-12)
    loose,_,ctl['loose']=propagate(data,mu,4.,2.e-10)
    wide,_,ctl['wide']=propagate(data,mu,6.,2.e-12)
    static,_,ctl['frozen']=propagate(data,mu,6.,2.e-12,True)
    half_data=get_fields(model,exe,True)
    half,G,ctl['half']=propagate(half_data,mu,4.,2.e-12)
    half_ev,half_alpha=half_data[0](half_data[2]).T
    ctl['potential_mismatch']=mismatch
    ctl['half_potential_mismatch']=half_data[-1]
    ctl['half_response_change']=float(np.max(abs((main[2]-half[2])/F)))
    ctl['half_ratio_change']=float(np.max(abs(main[2]/F-half[2]/G)))
    ctl['tolerance_change']=float(np.max(abs((main[2]-loose[2])/F)))
    ctl['width_change']=float(np.max(abs((main[2]-wide[2])/F)))
    ctl['spin_split']=float(np.max(abs(main[2,:,::2]-main[2,:,1::2])/F[:,::2]))
    modes=[]
    for i,c in enumerate(sc):
        pulse=i//len(OFFSETS)
        for k,z in enumerate(ZS):
            pair=slice(2*k,2*k+2)
            ref=float(F[i,2*k])
            modes.append(dict(pulse=pulse,offset=OFFSETS[i%len(OFFSETS)],z=z,
                        alpha=float(alpha[i]),electric=float(ev[i]),potential=float(center_A[i]),
                        l=float(np.sqrt(ev[i]*z/np.pi)*alpha[i]),lcfa=ref,
                        half_lcfa=float(G[i,2*k]),half_electric=float(half_ev[i]),
                        half_alpha=float(half_alpha[i]),half=half[2,i,pair].tolist(),
                        main=main[:,i,pair].tolist(),wide=wide[:,i,pair].tolist(),
                        loose=loose[2,i,pair].tolist(),frozen=static[2,i,pair].tolist()))
    return dict(peak_s=peaks,half_peak_s=half_data[3],spin=list(SIGNS),mu=mu,checks=ctl,modes=modes)


def verify(result):
    checks=result['checks']
    for name in ('main','wide','half','loose','frozen'):
        m=checks[name]
        limit=1.e-7 if name=='loose' else 1.e-9
        check(m['norm_defect']<limit and m['clock_error']<1.e-7,name+' transport')
        check(m['max_relative'][2]<(2.e-7 if name=='frozen' else 4.e-6),name+' passage')
    check(.09<checks['main']['max_relative'][0]<.13 and
          checks['main']['max_relative'][1]<1.5e-4,'endpoint effects')
    for key,limit in {'potential_mismatch':3.e-6,'half_potential_mismatch':8.e-7,
                      'half_response_change':8.e-5,'half_ratio_change':1.5e-6,
                      'tolerance_change':1.e-7,'width_change':1.e-6,
                      'spin_split':1.e-8}.items():
        check(checks[key]<limit,key)
    check(result['spin']==list(SIGNS) and len(result['modes'])==40,'sample size')
    for row in result['modes']:
        target=np.exp(-np.pi*result['mu']**2/row['electric']-row['z'])
        check(abs(row['lcfa']/target-1)<1.e-12,'local probability')
        check(row['electric']>.015 and row['half_electric']>.015,'passage field')


def compare(fresh,saved):
    for key in ('peak_s','half_peak_s','mu'):
        np.testing.assert_allclose(fresh[key],saved[key],rtol=2.e-9,atol=0.)
    for x,y in zip(fresh['modes'],saved['modes'],strict=True):
        check(x.keys()==y.keys(),'mode metadata')
        for key in y:
            np.testing.assert_allclose(x[key],y[key],rtol=2.e-7,atol=0.,err_msg=key)
    # Tiny differences such as signed spin splittings are tested by limits.
    # Match the maxima that summarize the physical endpoint comparisons.
    for key in ('main','wide','half','loose','frozen'):
        np.testing.assert_allclose(fresh['checks'][key]['max_relative'],
                                   saved['checks'][key]['max_relative'],
                                   rtol=2.e-6,atol=1.e-7)


if __name__=='__main__':
    import sys
    if len(sys.argv)>2:
        raise SystemExit('usage: spin.py [directory-containing-run.py]')
    root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else HERE
    model=run_path(str(root/'run.py'))
    saved=json.loads((HERE/'spin.json').read_text())
    verify(saved)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'compute'
        model['compile_cpp'](exe)
        fresh=compute(model,exe)
    verify(fresh)
    compare(fresh,saved)
    print(json.dumps(fresh['checks'],indent=2))
    print('Verified 40 passages in both spin blocks, with endpoint and grid controls.')

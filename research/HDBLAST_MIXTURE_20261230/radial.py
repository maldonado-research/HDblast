"""Check the wall trace derivative with one-sided measurements inside the gap."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline

ELL=np.array([63.,63.,35.,35.])


def dot(v,w):
    return (v*w).sum(axis=1)


def samples(path):
    with np.load(path) as z:
        d,emitter,v,n,r,lapse,phi,q,char,trace,cells=[
            z[k] for k in 'd emitter v n r a phi q char trace cells'.split()]
    R,k,rho,tau,j,P,p=d[:,[0,1,2,5,28,29,30]].T
    sigma=1.125+rho
    a=sigma-3*(rho+p)
    select=(R>=4.)&(R<=4.75)
    V,N=dot(v,v),dot(n,n)
    G=dot(ELL*trace,trace)/R**2
    E=(V+N+G)/2
    t=(V-N)/2-G/6
    s=(V-N-G)/2
    assert np.max(abs(s-(P+3*t-E)/3))<1.e-16
    assert np.max(abs(E-P-G))<1.e-16
    assert np.max(abs(j+dot(v,n)))<1.e-16

    # Interior field invariant, with char = 2*psi_u - H*q and q = psi_r.
    field=(dot(q,char)/lapse-dot(ELL[None,:,None]*phi,phi)/r**2)/2
    # At the wall use the evolved trace itself, not the radial integral
    # estimate for phi. Both agree in the continuum limit.
    edge_difference=field[:,0]-s
    field[:,0]=s
    # y = cells * (1/r - 1/R) / (1/emitter - 1/R), increasing inwards.
    # At fixed u, partial_y = -dx (U+n). n points to increasing radius.
    dx=R**2*(1/emitter-1/R)/(cells*R*(sigma+k))
    st=CubicSpline(tau,s)(tau,1)
    weights=np.array([-137.,300.,-300.,200.,-75.,12.])/60
    # The primary one-sided stencil uses y=0,..,5. A shorter one tests
    # sensitivity to the radial differentiation order.
    sn=-(field[:,:6]@weights)/dx-st
    short=np.array([-11.,18.,-9.,2.])/6
    sn4=-(field[:,:4]@short)/dx-st
    # A third stencil follows a curve tangent to -n, with no time
    # derivative of the wall stress. No extrapolation is used on the test rows.
    ortho=np.zeros_like(tau)
    for i,weight in enumerate(short):
        shifted=tau[select]+i*dx[select]
        assert shifted[-1]<tau[-1]
        ortho[select]-=weight*CubicSpline(tau,field[:,i])(shifted)/dx[select]

    # Independent wall expression from the scalar wave equation.
    assert max(d[:,9])<0 and max(abs(d[:,31]))==0
    dv=-20*n-3*k[:,None]*v-(64+ELL[None,:]/R[:,None]**2)*trace
    dn=CubicSpline(tau,n)(tau,1)
    kg=(dot(v,dn)-dot(n,dv)-a*(V-N)+3*k*j+3*sigma*N
        -2*dot(ELL*trace,n)/R**2+sigma*G)
    assert np.min(np.array([sn,sn4,ortho,kg])[:,select])>0.
    result=dict(R=R,tau=tau,s=s,L=3*s,s_n=sn,nR=sigma*R,a=a,j=j,E=E,P=P,t=t,
                k=k,sigma=sigma,s_tau=st,s_n4=sn4,s_ortho=ortho,s_kg=kg,edge=edge_difference)
    return {key:value[select] for key,value in result.items()}


def records(folder):
    for grid in ('pilot','mesh'):
        for case in ('disabled','centered','offset'):
            run=grid+'_'+case
            data=samples(folder/(run+'_fields.npz'))
            R,s,sn,kg=[data[key] for key in ('R','s','s_n','s_kg')]
            delta=abs(sn-kg)
            force=-data['a']-sn/(2*s)
            assert np.all(np.diff(R)>0.) and max(force)<-12.28
            for key in ('s_n4','s_ortho','s_kg'):
                assert max(-data['a']-data[key]/(2*s))<-12.24
            summary=dict(run=run,count=len(R),min_sn=min(sn),max_sn=max(sn),
                         max_error=max(delta),at_R=R[np.argmax(delta)],
                         median_error=np.median(delta),max_relative=max(delta/kg),
                         max_short=max(abs(data['s_n4']-kg)),
                         max_ortho=max(abs(data['s_ortho']-kg)),
                         max_edge=max(abs(data['edge'])),min_force=min(force),max_force=max(force))
            yield run,summary,data


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',type=Path,help='outputs of profiles.py')
    ap.add_argument('--samples',type=Path,help='write all 5732 samples')
    ap.add_argument('--summary',type=Path,help='write the six summary rows')
    ap.add_argument('--stress',type=Path,help='verify wall samples against SUPPLY stress.csv')
    args=ap.parse_args()
    summaries=[]
    values=[]
    for run,summary,data in records(args.folder):
        summaries.append(summary)
        print(run,summary['count'],'max |ns - KG|',summary['max_error'],
              'max relative',summary['max_relative'],'maximum F',summary['max_force'])
        for fields in zip(*data.values(),strict=True):
            values.append(dict(run=run,**dict(zip(data,fields,strict=True))))
    assert len(values)==5732
    if args.stress:
        with args.stress.open() as f:
            for row,ref in zip(values,csv.DictReader(f),strict=True):
                assert row['run']==ref['run']
                R,rho,rhoq,D,x,inc,ret,j,P=[float(ref[key]) for key in
                    ('R','rho','rhoq','reserve','excess','incoming','returned','j','normal')]
                E=(inc+ret)/2-P
                V=20*(rho-rhoq-1.e-4*D/R**4)-(E-P)-64*.0055**2*(1+x)
                expected=dict(R=R,s=V-E,j=j,P=P,E=E,t=V-E+(E-P)/3)
                assert all(abs(row[key]-x)<1.e-10 for key,x in expected.items())
        print('Checked all wall samples against SUPPLY.')
    for path,rows in [(args.samples,values),(args.summary,summaries)]:
        if path is not None:
            with path.open('w',newline='') as out:
                writer=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
                writer.writeheader()
                writer.writerows(rows)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled.')
    main()

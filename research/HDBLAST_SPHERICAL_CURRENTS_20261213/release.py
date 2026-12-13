"""Use the same drive to compare different retained subspaces."""
import json,sys,subprocess
from tempfile import TemporaryDirectory
from io import StringIO
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from scipy.interpolate import CubicSpline

HERE=Path(__file__).resolve().parent
DOC=json.loads((HERE/'base/base/input.json').read_text())
SRC=np.load(HERE/'paths.npz')
NAMES=['s']+[k+j for k in 'xyKRJ' for j in ['3','12','14','G','16','minus','G2']]+['D','massWork']


def require(ok,label):
    if not ok:raise ArithmeticError(label)


def build(exe):
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',
                    HERE/'release.cpp','-o',exe],check=True)


def points(same,n,l,m,count):
    a,r=roots_legendre(n)
    pts=[]
    for t,w in zip((a+1)/2,r/2):
        b=np.sqrt(11)*t**5
        q=np.sqrt(2*(t if same else 1-t))
        z=np.sqrt(13/11)
        u=z*b*(12*t-11)
        for i in range(l):
            angle=np.pi*(i+.5)/l
            for k in range(m):
                psi=np.pi*(k+.5)/m
                if count<=4:psi*=.5
                r=np.sqrt(t*(1-t))
                sn,cs=np.sin(psi),np.cos(psi)
                d=24*z*b*r*sn
                h=np.zeros((7,3))
                h[0]=q*np.array([np.cos(angle),np.sin(angle),0])
                h[1,0]=b
                h[2]=np.array([12*u,0,d])/np.sqrt(168)
                h[3]=np.array([2*u,0,-d])/np.sqrt(28)
                if count>4:
                    scale=np.sqrt(15/11)
                    L=scale*(66-156*t+91*t*t)
                    L1,L2=scale*(-156+182*t),scale*182
                    U=np.array([L*b,0.,0.])
                    C=np.array([12*L*b,0.,2*b*r*L1*sn])
                    D=b*np.array([2*(12*t-11)*L1-4*r*r*L2*cs*cs,
                                  -4*r*r*L2*cs*sn,-24*r*L1*sn])/224
                    sol=U-D
                    h[4]=(C+14*sol)/(30*np.sqrt(13*14/(15*16)))
                    h[5]=(16*sol-C)/(30*np.sqrt(2/(14*15)))
                    h[6]=D/np.sqrt(52/224)
                h[count:]=0.
                pts.append([w/l/m,*h.ravel()])
    pts=np.array(pts)
    v=pts[:,1:].reshape(-1,7,3)
    gram=np.einsum('a,aij,akj->ik',pts[:,0],v,v)
    require(np.max(abs(gram-np.diag([1.]*count+[0.]*(7-count))))<1e-13,'spatial norm')
    return pts


def solve(exe,pulse=0,same=True,n=16,l=6,m=4,step=96,stop=525600,count=4):
    item=DOC['inputs'][str(pulse)+'-16384']
    a0=item['crossings']['contact']['a']
    rate=DOC['rate']
    name='main'+('same' if same else 'apart')+str(pulse)
    path=dict(zip(SRC['labels'],SRC[name].T))
    start=360000
    i=np.flatnonzero(path['s']==start).item()
    nodes=np.append(np.arange(start,stop,step),stop)
    times=.5*(nodes[:-1]+nodes[1:])
    a=CubicSpline(path['s'],path['alpha'])(times)
    g=CubicSpline(path['s'],path['u'])(times)*item['B']*a/rate
    pts=points(same,n,l,m if count>2 else 1,count)
    buf=StringIO()
    print(len(pts),len(times),start,file=buf)
    print(*(np.array([3,12,14,0,16,-14,0])/(a0*rate)),file=buf)
    for f in 'xy':
        print(path[f+'3'][i],path[f+'12'][i],0,0,0,0,0,file=buf)
    np.savetxt(buf,pts,fmt='%.17g')
    np.savetxt(buf,np.stack([nodes[1:],np.diff(nodes)/a,g,DOC['mu']*a],axis=1),fmt='%.17g')
    out=subprocess.run([exe],input=buf.getvalue(),text=True,capture_output=True)
    if out.returncode:raise ArithmeticError(out.stderr)
    values=np.loadtxt(StringIO(out.stdout))
    err=[float(v) for v in out.stderr.split()]
    require(np.isfinite(values).all() and len(err)==3 and max(err)<1e-11,'balance')
    return values,err


def cases():
    sets=[('two',16,6,1,96,2),('three',16,6,4,96,3),('four',16,6,4,96,4),
          ('ref',24,8,6,96,4),('half',16,6,4,48,4),('dense',36,6,6,96,4),
          ('denseB',48,6,8,96,4),('seven',16,6,6,96,7),('sevenB',24,6,8,96,7),
          ('sevenC',36,8,12,96,7),('sevenT',24,6,8,48,7)]
    for key,n,l,m,h,count in sets:
        for kind in ['same','apart']:
            for i in [0,1]:
                name=key+kind+str(i)
                group={'two':'initial','three':'initial','four':'initial','seven':'second',
                       'ref':'refine','half':'refine','dense':'second','denseB':'spatial',
                       'sevenB':'spatial','sevenC':'band','sevenT':'band'}[key]
                yield name,group+str(i),dict(pulse=i,same=kind=='same',n=n,l=l,m=m,step=h,count=count)


def analyze(opts,a,err):
    d=dict(zip(NAMES,a.T))
    def row(t):
        return dict(zip(NAMES,map(float,a[np.flatnonzero(d['s']==t).item()])))
    def diagnostic(t):
        j=np.flatnonzero(d['s']<=t)
        return {k:float(max(abs(d[k][j]))) for k in ['y3','y12','y14','yG','y16','yminus','yG2']}
    require(max(err)<1e-11 and np.isfinite(a).all(),'balance')
    for k in ['G','G2']:
        require(np.max(abs(d['K'+k]+.5*d['y'+k]**2))<1e-14,'curl-free')
    # Integer times are endpoints on all meshes.
    return dict(options=opts,early=row(470400),end=row(525600),maxAbs=diagnostic(525600),
                minK3=float(min(d['K3'])),maxK3=float(max(d['K3'])),errors=err)


def compare(a,b):
    require(a['options']==b['options'],'settings')
    for k in ['early','end','maxAbs']:
        for name,x in a[k].items():
            y=b[k][name]
            atol=2e-20 if name in ('K3','R3') else 1e-13
            require(abs(x-y)<=atol+abs(y)*3e-6,(k,name,x,y))
    for k in ['minK3','maxK3']:
        require(abs(a[k]-b[k])<1e-20+abs(b[k])*3e-6,k)


if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'restart'
        build(exe)
        expected=json.loads((HERE/'release.json').read_text())
        require(set(expected)=={k for k,_,_ in cases()},'all cases')
        seen=False
        for key,group,opts in cases():
            if sys.argv[1:] and group not in sys.argv[1:]:continue
            seen=True
            compare(analyze(opts,*solve(exe,**opts)),expected[key])
            print('Verified',key,flush=True)
        require(seen,'case selection')

from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as ch
sys.path.insert(0,str(here))
from draw import *
sys.path.insert(0,str(here.parent))
import wall
T6=wall.T6
def case(ell,rate):
    d=wall.solve(35,ell,rate)
    return {k:ch.Chebyshev.fit(d['u'],d[k],len(d[k])-1,domain=(0,T6)) for k in d}
def zeros(k):
    return [y.real for y in k.roots() if abs(y.imag)<1.e-7 and 1.e-5<y.real<T6]
cases={(l,r):case(l,r) for l in [2,4] for r in [.25,1,4]}
main=cases[2,1]
vn = r',font=\sffamily\bfseries'
tick = 'grey,line width=.55pt'
def xlabels(h,vals,X,form,caption):
    p=''
    for i,u in enumerate(vals):
        x=X(u)
        p += line(x,h,x,h+4,tick)+label(x,h+13,form(u,i))
    p += label((X(vals[0])+X(vals[-1]))/2,h+31,caption,'marine','center',bold)
    return p
def panel():
    l,r=45,414
    X = lambda u:l+(r-l)*u/T6
    u=np.linspace(0,T6,170)
    p=begin
    for name,col,key,top,vmax,vmin,ticks in [('Source · exterior null curvature','ember','Wgap',8,.5,-1.75,[0,-.75,-1.5]),('Wall · intrinsic electric Weyl curvature','tide','E4',124,1.5,-1.5,[-1,0,1])]:
        p += label(0,top-12,name,col,'west',vn)+label(464,top-12,r'Coefficient $\times 1{,}000$','grey','east')
        y=lambda v:top+84*(vmax-v)/(vmax-vmin)
        for i in ticks:
            p += line(l,y(i),r,y(i),tick if i==0 else 'mist,line width=.55pt')
            p += label(l-7,y(i),rf'${i:g}$','grey','east')
        p += line(l,top,l,top+84,tick)
        p += curve(X(u),y(1e3*main[key](u)),col)
        x0=zeros(main[key])[0]
        p += dot(X(x0),y(0),col,3.5)
        v=1e3*main[key](T6)
        p += dot(r,y(v),col)+label(r+7,y(v),rf'${v:+.3f}$',col,'west',bold)
        if key=='Wgap':
            p += line(X(x0)-3,y(0)+4,X(x0)-30,y(0)+27,'ember,line width=.75pt')
            p += label(X(x0)-34,y(0)+30,rf'Zero at $u\simeq {x0:.5f}$',col,'east',bold+',fill=white,inner sep=2pt')
        else:
            p += line(X(x0)-4,y(0)-3,X(x0)-31,y(0)-21,'tide,line width=.75pt')
            p += label(X(x0)-35,y(0)-21,rf'Zero at $u\simeq {x0:.5f}$',col,'east',bold+',fill=white,inner sep=2pt')
    p += line(l,208,r,208,tick)
    p += xlabels(208,[0,.1,.2,.3,T6],X,lambda x,i:f'{x:.3f}' if i==4 else f'{x:g}',r'Emission time $u$ in source units')
    Path('signals.tex').write_text(p+end)

def path():
    l,r,top,b=42,446,12,156
    X=lambda u:l+(r-l)*u/wall.RETURN
    Y=lambda a:b-(b-top)*(np.log(a/1.8)/np.log(6/1.8))
    u=np.linspace(0,T6,120)
    rr=main['r'](u)
    def inward(t,a):
        s,j,b0,bt,mu=wall.source_background(t)
        return -(1+a*a-mu/a**2)/(2*b0)
    step=wall.RETURN/320
    ret=[wall.CATCH]
    for i in range(320):
        t=i*step
        a=ret[-1]
        a1=inward(t,a)
        a2=inward(t+step/2,a+step*a1/2)
        a3=inward(t+step/2,a+step*a2/2)
        a4=inward(t+step,a+step*a3)
        ret.append(a+step*(a1+2*a2+2*a3+a4)/6)
    assert abs(ret[-1]-1.8)<1e-11
    retu=step*np.arange(321)
    p=begin+label(0,-7,'One outgoing pulse and its first return','marine','west',vn)+label(464,-7,'Radius on a logarithmic scale','grey','east')
    p += r'\fill[wash] '+' -- '.join(point(x,y)for x,y in zip(X(u),Y(rr)))+' -- '+point(X(T6),Y(np.interp(T6,retu,ret)))+' -- '+' -- '.join(point(X(t),Y(a))for t,a in zip(retu[::-1],ret[::-1])if t<T6)+' -- cycle;\n'
    for a,txt in [(1.8,'1.8'),(wall.CATCH,'2.467'),(4,'4'),(6,'6')]:
        p+=label(l-6,Y(a),txt,'grey','east')
        p+=line(l,Y(a),X(T6),Y(a))
    p+=line(l,b,r,b,'marine,line width=1.1pt')
    p+=line(l,b,l,Y(wall.CATCH),'tide,line width=1.0pt,->')
    p+=line(X(T6),b,X(T6),Y(6),'tide,line width=.95pt,->')
    p+=curve(X(u),Y(rr),'tide')
    p+=curve(X(retu),Y(np.array(ret)),'ember',',dash pattern=on 5pt off 2pt')
    p+=dot(X(T6),Y(6),'tide')+dot(l,Y(wall.CATCH),'tide')+dot(r,b,'ember')
    p+=label(55,34,'Expanding wall','tide','west',bold)
    p+=line(147,36,X(.245),Y(main['r'](.245))-4,'tide,line width=.65pt')
    p+=label(52,85,'First light','tide','west',bold)
    p+=line(l+10,93,l+1,Y(wall.CATCH)-5,'tide,line width=.65pt')
    p+=label(209,101,'First returning ray','ember','west',bold)
    p+=line(220,109,X(.18),Y(np.interp(.18,retu,ret))-4,'ember,line width=.65pt')
    p+=label(54,b-9,'Source','marine','west',bold)
    p+=line(X(T6)+4,42,X(T6)+30,42,'grey,line width=.55pt')
    p+=label(X(T6)+7,32,'Cutoff','marine','west',bold)
    p += xlabels(b,[0,.1,.2,.3,T6,wall.RETURN],X,lambda x,i:f'{x:.3f}' if i>=4 else f'{x:g}',r'Emission time $u$ in source units')
    Path('rays.tex').write_text(p+end)

def contrast():
    l,r,top,b=38,409,11,129
    a=1.50
    z=main['tau'](T6)
    X=lambda t:l+(r-l)*(t-a)/(z-a)
    Y=lambda k:top+(b-top)*(180-k)/210
    p=begin+label(0,-9,'Radiation density perturbation late in the pulse','marine','west',vn)+label(464,-9,r'Coefficient $\times 10^6$','grey','east')
    for k in (0,60,120,180):
        p+=line(l,Y(k),r,Y(k),tick if k==0 else 'mist,line width=.55pt')+label(l-8,Y(k),str(k),'grey','east')
    p+=line(l,top,l,b,tick)+line(l,b,r,b,tick)
    u1=next(x for x in (main['tau']-a).roots()if np.isreal(x) and 0<x.real<T6).real
    u=np.linspace(u1,T6,100)
    for rate,col,sty in [(1,'tide',''),(4,'ember',',dash pattern=on 4pt off 2pt')]:
        g=cases[2,rate]
        q=1e6*g['dgeo'](u)
        p+=curve(X(g['tau'](u)),Y(q),col,sty)+dot(r,Y(q[-1]),col)
        p+=label(r+7,Y(q[-1]),rf'${q[-1]:+.2f}$',col,'west',bold)
        yy=21 if rate==1 else 38
        p+=line(297,yy,323,yy,col+',line width=1.6pt'+sty)+label(332,yy,'Rate '+str(rate),col,'west',bold+',fill=white,inner sep=2pt')
    zero=cases[2,4]['tau'](zeros(cases[2,4]['dgeo'])[0])
    p+=dot(X(zero),Y(0),'ember')
    p+=line(X(zero)-3,Y(0)+2,X(zero)-28,Y(0)+8.9,'ember,line width=.65pt')
    p+=label(X(zero)-30,Y(0)+8.9,rf'Zero at $\tau\simeq {zero:.4f}$','ember','east',bold)
    p+=xlabels(b,[1.5,1.6,1.7,z],X,lambda tau,i:f'{tau:.3f}' if i==3 else f'{tau:.1f}',r'Wall proper time $\tau$ since first light')
    Path('contrast.tex').write_text(p+end)
def table():
    out=''
    for (ell,rate),data in cases.items():
        ws=zeros(data['Wgap'])
        we=zeros(data['E4'])
        assert len(we)==1 and len(ws)<=1
        zero=f'{ws[0]:.5f}' if ws else '---'
        arrival=f"{data['r'](ws[0]):.4f}" if ws else '---'
        out+=rf"{ell} & {rate} & {zero} & {arrival} & {we[0]:.5f} & {data['r'](we[0]):.4f} & ${1e6*data['dgeo'](T6):+.2f}$\\"+'\n'
        if ell==2 and rate==4:out+=r'\addlinespace[4pt]'+'\n'
    Path('comparison.tex').write_text(out+r'\bottomrule'+'\n')
panel()
path()
contrast()
table()
def kinetic():
    def gas(n, gamma):
        d=wall.solve(n,2,1,gamma=gamma)
        return zeros(ch.Chebyshev.fit(d["u"],d["E4"],n-1))[0]
    X=lambda x:46+40*x
    Y=lambda u:17+94*(.3135-u)/.0035
    p=begin+label(0,-5,r'Where the wall’s electric Weyl curvature crosses zero','marine','west',vn)+label(464,-5,r'$\ell=2,\ \gamma=1$','grey','east',bold)
    for i in range(310,314):
        p+=line(46,Y(i*.001),446,Y(i*.001))+label(39,Y(i*.001),f'{i/1000:.3f}','grey','east')
    p+=line(46,17,46,111,tick)+line(46,111,446,111,tick)
    vs=zeros(main['E4'])[0]
    p+=line(46,Y(vs),446,Y(vs),'ember,line width=1.2pt,dash pattern=on 5pt off 2pt')
    p+=label(435,Y(vs)+11,rf'Perfect fluid · $u\simeq {vs:.5f}$','ember','east',bold+',fill=white,inner sep=1pt')
    v=np.linspace(0,10,41)
    y=np.array([gas(37,gamma) for gamma in v])
    p+=curve(X(v),Y(y),'tide')
    for i in (0,12,40):
        p+=dot(X(v[i]),Y(y[i]),'tide')
    p+=label(X(0)+7,Y(y[0])-1,'Free streaming','tide','west',bold)
    p+=line(X(3),Y(y[12])-5,X(3)+15,Y(y[12])-32,'tide,line width=.65pt')
    p+=label(X(3)+19,Y(y[12])-32,rf'$\Gamma=3$ · $u\simeq{y[12]:.5f}$','tide','west',bold+',fill=white,inner sep=2pt')
    p+=xlabels(111,[0,2,4,6,8,10],X,lambda v,i:str(v),r'Wall relaxation rate $\Gamma$ in inverse proper time')
    Path('kinetic.tex').write_text(p+end)
kinetic()

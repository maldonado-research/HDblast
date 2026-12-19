"""Regenerate all diagrams and numerical rows from the study equations."""
import numpy as np
from numpy.polynomial import Chebyshev
import echo
import clock
from draw import begin, end, line, point, label, curve, dot, bold

title = r',font=\sffamily\bfseries'
axis = 'grey,line width=.55pt'
start, stop = echo.RET, echo.END


def plot_data():
    delta, reference, _ = echo.solve(n=31)
    def interpolate(data):
        return {k: Chebyshev.fit(delta['u'], y, len(y)-1) for k, y in data.items()}
    return interpolate(delta), interpolate(reference)


def traces(data):
    l, r = 39., 409.
    x = lambda u: l+(u-start)*(r-l)/(stop-start)
    u = np.linspace(start, stop, 151)
    p = begin
    for t, text, exp, col, key, low, high, levels in [
        (14, 'Change in tidal curvature', 3, 'ember', 'Wgap', -6.5, .5, (0,-2,-4,-6)),
        (143, 'Change in emitted power', 9, 'tide', 'power', -1, 40, (0,10,20,30,40))
    ]:
        p += label(0,t-17,text,col,'west',title)
        p += label(463,t-17,rf'Coefficient $\times 10^{exp}$','grey','east')
        y = lambda v: t+89*(high-v)/(high-low)
        for z in levels:
            p += line(l,y(z),r,y(z),axis if z==0 else 'mist,line width=.55pt')
            p += label(l-8,y(z),rf'${z}$','grey','east')
        p += line(l,t,l,t+89,axis)
        p += line(x(.65),t,x(.65),t+89,'grey,line width=.65pt,dash pattern=on 2pt off 2pt')
        p += curve(x(u),y(data[key](u)*10**exp),col)
        for position in (.65, stop):
            z = data[key](position)*10**exp
            p += dot(x(position),y(z),col)
            anchor = 'east' if position == .65 else 'west'
            gap = -7 if position==.65 else 7
            offset = (12 if key=='Wgap' else -13) if position == .65 else 0
            p += label(x(position)+gap,y(z)+offset,rf'${z:+.3f}$',col,anchor,bold+',fill=white,inner sep=1pt')
        if key=='power':
            p += curve(x(u),y(data['patch'](u)*1e9),'marine',',dash pattern=on 4pt off 2pt')
            v = data['patch'](stop)*1e9
            p += dot(r,y(v),'marine')+label(r+7,y(v),rf'${v:+.3f}$','marine','west',bold)
            p += line(55,157,78,157,'tide,line width=1.65pt')+label(86,157,'Per current area','tide','west',bold+',fill=white,inner sep=2pt')
            p += line(55,174,78,174,'marine,line width=1.65pt,dash pattern=on 4pt off 2pt')+label(86,174,'Fixed patch','marine','west',bold+',fill=white,inner sep=2pt')
    for i, text in [(start,'0.50491'),(.58,'0.58'),(.65,'0.65'),(.72,'0.72'),(stop,'0.78910')]:
        p += line(x(i),230,x(i),235,axis)
        p += label(x(i),244,text)
    p += label((l+r)/2,262,r'Source time $u$ since launch','marine','center',bold)
    return p+end


def rays(data):
    l,r,top,b = 45.,440.,14.,198.
    x = lambda t:l+(r-l)*t/stop
    y = lambda z:top+z*(b-top)*echo.e
    def path(f, t0, z, t1):
        t = np.linspace(t0,t1,321)
        out = [z[0]]
        for a, h in zip(t,np.diff(t)):
            z = clock.step(f,a,z,h)
            out.append(z[0])
        return t,np.array(out)
    u, inv = path(clock.wall,0.,clock.initial,stop)
    assert abs(inv[-1]) < 1e-9
    p = begin+label(0,-5,'The first return paths','marine','west',title)
    p += label(463,-5,'Vertical scale uses inverse radius','grey','east')
    p += r'\fill[wash] '+ ' -- '.join(point(a,i) for a,i in zip(x(u),y(inv)))+' -- '+point(r,b)+' -- '+point(l,b)+' -- cycle;\n'
    for a, text in [(0,r'$\infty$'),(1/6,'6'),(1/3,'3'),(1/echo.e,'1.8')]:
        p += label(l-8,y(a),text,'grey','east')
        p += line(l,y(a),r,y(a))
    p += line(l,b,r,b,'marine,line width=1.2pt')
    p += line(l,top,l,b,axis)
    p += curve(x(u),y(inv),'tide')
    p += dot(r,top,'tide')
    p += line(l,b,l,y(inv[0]),'tide,line width=1.2pt,->')
    for i, t in enumerate((start,.65,stop)):
        d = data['foot'](t)
        a = data['wall_radius'](t)
        times,z = path(clock.ray,d,(1/a,0.),t)
        assert abs(z[-1]-1/echo.e)<1e-10
        style = ['',',dash pattern=on 4pt off 2pt',''][i]
        col = ('ember','grey','marine')[i]
        p += curve(x(times),y(z),col,style)
        p += dot(x(t),b,col)+dot(x(d),y(1/a),col)
    for t,txt in [(0,'0'),(.2,'0.2'),(.35,'0.35'),(start,'0.50491'),(.65,'0.65'),(stop,'0.78910')]:
        p+=line(x(t),b,x(t),b+4,axis)+label(x(t),b+13,txt)
    p+=label((l+r)/2,b+30,r'Source time $u$ on an outgoing ray','marine','center',bold)
    p+=label(58,top+24,'Expanding wall','tide','west',bold)+line(117,top+32,153,102,'tide,line width=.6pt')
    p+=label(57,b-11,'Emitter','marine','west',bold)
    p+=label(60,91,'First light','ember','west',bold)+line(66,98,l+2,y(inv[0])-5,'ember,line width=.6pt')
    p+=label(305,111,'Limiting return','marine','west',bold)
    p+=line(331,118,306,165,'marine,line width=.6pt')
    p+=label(401,55,'Limit','tide','west',bold)+line(413,48,r-2,top+5,'tide,line width=.6pt')
    return p+end


def angular():
    p = begin
    x = lambda chi: 30+406*chi/np.pi
    y = lambda a: 61-64*a
    p += label(0,-4,'Power by polar angle','marine','west',title)
    p += label(463,-4,'Harmonic weighted by surface area','grey','east')
    for a,b,col in [(0,np.pi/3,'tide'),(np.pi/3,2*np.pi/3,'ember'),(2*np.pi/3,np.pi,'tide')]:
        chi = np.linspace(a,b,81)
        values = (4*np.cos(chi)**2-1)*np.sin(chi)**2
        p += rf'\fill[{col}!14] '+' -- '.join(point(i,j) for i,j in zip(x(chi),y(values)))+' -- cycle;\n'
        p += curve(x(chi),y(values),col)
    p += line(30,y(0),436,y(0),axis)
    for a,s in [(0,'0'),(np.pi/3,r'$\pi/3$'),(np.pi/2,r'$\pi/2$'),(2*np.pi/3,r'$2\pi/3$'),(np.pi,r'$\pi$')]:
        p+=line(x(a),y(0),x(a),y(0)+3,axis)+label(x(a)+(8 if a==2*np.pi/3 else -5 if a==np.pi/3 else 0),y(0)+13,s)
    p += label(104,14,'Excess','tide','center',bold)+label(362,14,'Excess','tide','center',bold)
    p += label(233,98,'Deficit','ember','center',bold)
    return p+end


def table(data,base):
    rows = ''
    for pos, name in [(.65,'0.65'),(stop,'$U$')]:
        for key, col, exp in [('Wgap',r'$w_g$',3), ('power',r'$J$',9), ('patch',r'$J/N$',9)]:
            orig = base[key](pos)
            diff = data[key](pos)
            rows += rf'{name} & {col} & ${orig:+.6f}$ & ${diff*10**exp:+.4f}\times10^{{-{exp}}}$ & ${abs(diff/orig):.4g}$\\'+'\n'
        if pos==.65:
            rows+=r'\addlinespace[4pt]'+'\n'
    import re
    rows = re.sub(r'e-0?(\d+)',r'\\times10^{-\1}',rows)
    return rows+r'\bottomrule'+'\n'


def generate(work):
    data, base = plot_data()
    for name,content in [('traces',traces(data)),('rays',rays(data)),
                         ('angular',angular()),('table',table(data,base))]:
        (work/(name+'.tex')).write_text(content)

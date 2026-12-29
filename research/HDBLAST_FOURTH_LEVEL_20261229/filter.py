"""Scalar shell mediator and weak recoil. Standard library only, see filter.md."""
import cmath
import csv
import io
import math
import sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

root = Path(__file__).resolve().parent
inputs = root.parent/'HDBLAST_UNMEASURED_20261229'
clock = root.parent/'HDBLAST_PROBE_20261229'
U = 40
durations = (.15, .20, .30, .35)


def read(folder, name):
    with (folder/(name+'.csv')).open() as f:
        yield from csv.DictReader(f)


def coefficients():
    a = defaultdict(lambda: [27+0j]+[0j]*6)
    for r in read(inputs, 'kick_moments'):
        powers = [int(r[s]) for s in 'ijk']
        if sum(powers) == 1:
            factor = -18
        elif sum(powers) == 2:
            if 2 in powers:
                d = (powers.index(2)+1)**2
                factor = 3*d/(d+2)
            else:
                factor = 6
        else:
            continue
        a[r['run'], r['stage']][int(r['h'])] += factor*complex(float(r['real']), float(r['imag']))
    assert len(a) == 12
    for r in read(inputs, 'kick'):
        c = a[r['run'], r['stage']]
        t = float(r['delay'])
        assert abs(mean(c, t)-float(r['V'])) < 1.e-9
        assert abs(mean(c, t, True)+float(r['linear'])) < 1.e-9
    return a


def mean(c, t, derivative=False):
    return math.fsum((1 if h==0 else 2)*(x*cmath.exp(2j*h*t)*
                     (2j*h if derivative else 1)).real for h,x in enumerate(c))


def response(c, delay, t):
    # Work from field response, displacement and momentum from direct retarded forcing.
    tau = math.tau
    rate = tau/t
    def window(z):
        return cmath.exp(1j*z)*math.sin(z)/z if z else 1
    linear = residual = 0j
    for h in range(-6,7):
        z = h*t
        v = (c[h] if h>=0 else c[-h].conjugate())*cmath.exp(2j*h*delay)
        form = window(z)*4*math.pi**4/((math.pi**2-z*z)*(4*math.pi**2-z*z))
        linear -= 2j*h*v*form
        residual -= 4*rate/(3*U)*v*(window(z-math.pi)-.5*(window(z)+window(z-tau)))
    # residual = d(q'/Omega + i q) / d theta at the end.
    assert abs(linear.imag) < 1.e-10
    assert abs(U*residual.imag-linear.real) < 1.e-9
    return linear.real, residual


def check_retarded(c, t, result):
    # Independent RK4 for the tangent ODE in u=s/T.
    scale = 4*math.tau/(3*U*t)
    def rhs(u, y):
        q0 = 1-math.cos(math.tau*u)
        return 1j*math.tau*y - scale*q0*mean(c,t*u)
    n, y = 512, 0j
    for j in range(n):
        a, b = j/n, (j+.5)/n
        k = rhs(a,y)/n
        l = rhs(b,y+k/2)/n
        m = rhs(b,y+l/2)/n
        p = rhs((j+1)/n,y+m)/n
        y += (k+2*l+2*m+p)/6
    assert abs(y-result) < 1.e-8*(1+abs(result))


def recoil():
    budget = {r['run']: F(r['budget']) for r in read(clock, 'clock')}
    cost = {(r['run'][:-4], r['stage']): F(r['K'])+F(r['free']) for r in
            read(clock, 'release') if r['run'].endswith('_150')}
    for (run,stage), c in sorted(coefficients().items()):
        e = cost[run,stage]
        assert e < 19 and budget[run] > 599 and budget[run]-e > 580
        for t in durations:
            w, z = response(c, 0, t)
            check_retarded(c, t, z)
            yield dict(run=run, stage=stage, T=t, W1=w, q1=z.imag, speed1=z.real,
                       residual2=U/2*abs(z)**2)


def exact_coefficients():
    pairs = defaultdict(lambda: [[F(27), F(0)]]+[[F(0),F(0)] for _ in range(6)])
    weights = dict(zip(('100','010','001','200','020','002','110','101','011'),
                       (-18,-18,-18,1,2,F(27,11),6,6,6)))
    for r in read(inputs, 'kick_moments'):
        w = weights.get(r['i']+r['j']+r['k'], 0)
        if w:
            target = pairs[r['run'], r['stage']][int(r['h'])]
            target[0] += w*F(r['real'])
            target[1] += w*F(r['imag'])
    return pairs


D = 10**36
Q = 10**14
N = 288
width = F(9,25)
step = width/N


def atan_inv(k,n):
    return sum(F((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(n))


pi_lo = 16*atan_inv(5,32)-4*atan_inv(239,33)
pi_hi = 16*atan_inv(5,33)-4*atan_inv(239,32)
assert 3 < pi_lo < pi_hi < 4 and pi_hi-pi_lo < F(1,D)


def phases(t,n):
    assert 0 < t <= width and t**51*D < math.factorial(51)
    def series(j):
        return math.floor(D*sum((-1)**(k//2)*t**k/math.factorial(k) for k in range(j,51,2)))
    a,b = series(0),series(1)
    x,y = D,0
    out = [(x,y)]
    for i in range(n):
        x,y = (x*a-y*b)//D,(y*a+x*b)//D
        out.append((x,y))
    return out


def tables():
    ph = phases(step,12*N)
    def kernel(n):
        z = n*step
        sinc = F(ph[abs(n)][1],D)/abs(z) if n else 1
        return math.floor(-D*pi_lo**2*sinc/((z-pi_lo)*(z-2*pi_lo)))
    out = []
    for j in range(N+1):
        row = []
        for h in range(7):
            up = kernel(h*j)
            down = kernel(-h*j) if h else 0
            row.append((up+down,up-down))
        out.append(row)
    return ph,out


def recoil_floor(key, a, ph, table):
    assert sum(abs(x)+abs(y) for x,y in a) < 1000
    assert a[0][1]==0
    m2 = sum(8*h*h*(abs(x)+abs(y)) for h,(x,y) in enumerate(a))
    err = math.ceil(Q*(step**2*m2/8+F(1,10**12)))
    # At each (d,T) mesh vertex evaluate R using conjugate-paired harmonics.
    xys = [(math.floor(D*x), math.floor(D*y)) for x,y in a]
    rot = []
    for ell in range(2*N+1):
        row = []
        for h,(x,y) in enumerate(xys):
            c,s = ph[ell*h]
            row.append((x*c-y*s,y*c+x*s))
        rot.append(row)
    out = []
    for j in range(N+1):
        row = []
        for i in range(N+1-j):
            x = y = 0
            for (u,v),(a1,b1) in zip(rot[2*i+j],table[j]):
                x += u*a1
                y += v*b1
            row.append((Q*x//D**3, Q*y//D**3))
        out.append(row)
    # Sign of the work derivative is opposite to Im R. Check decimal nodes exactly.
    assert step == F(1,800)
    assert out[120][0][1] < -100 and out[120][120][1] > 100
    assert out[240][0][1] > 100
    offset = key[0].startswith('B10b1_') and key[1]=='pulse'
    assert (out[160][0][1] if offset else -out[160][0][1]) > 100
    # Project along the sum of the three vertex vectors.
    def edge(nodes):
        x = sum(a1 for a1,_ in nodes)
        y = sum(b1 for _,b1 in nodes)
        def project(a,b):
            return min(a*u+b*v for u,v in nodes)//(1+math.isqrt(a*a+b*b)) - err
        floor = project(x,y)
        if floor < Q//10:
            for (u,v),(r,s) in zip(nodes,nodes[1:]+nodes[:1]):
                floor = max(floor,project(v-s,r-u),project(s-v,u-r),project(u,v))
        return floor
    value = Q*1000
    for j in range(N):
        for i in range(N-j):
            lo = edge((out[j][i],out[j][i+1],out[j+1][i]))
            if i+j < N-1:
                lo = min(lo, edge((out[j+1][i+1],out[j][i+1],out[j+1][i])))
            assert lo > 0,(key,i,j,lo)
            value = min(value, int(8*pi_lo*lo*10**6/(3*U*step*(j+1)*Q)))
    assert value > 0
    return value


def sweep():
    ph,table = tables()
    for k,a in sorted(exact_coefficients().items()):
        n = recoil_floor(k,a,ph,table)
        yield dict(run=k[0],stage=k[1],speed_position_norm_min=f"{n//10**6}.{n%10**6:06d}")


def c8(m, r):
    if r == 1:
        return m*m*(m*m-1)
    if m < 9:
        return 48 if m == 8 else 0
    return m**4-145*m*m+336*m+2592


def counted(M, r):
    from itertools import product
    weights = defaultdict(int)
    for a,b,c,d in product(range(r,M+1),repeat=4):
        s = a+b+c+d
        if s%2 == 0:
            overlap = min(a+b,c+d)-max(abs(a-b),abs(c-d))
            weights[s//2] += 6*max(0,overlap)
    return weights


def vacuum():
    # P1 and W1 for vacuum, W4 for exactly four particles in the high sector.
    k = 20000
    scale = 10**19
    pi = math.floor(D*pi_lo)
    probes = [(3,1),(4,1),(4,4)]
    weights = [counted(M,r) for M,r in probes]
    assert sum(2*m*x for m,x in weights[0].items()) == 8*594
    assert sum(2*m*x for m,x in weights[1].items()) == 8*2610
    assert sum(2*m*x for m,x in weights[2].items()) == 8*96
    for r in (1,4):
        all_terms = counted(20,r)
        assert all(all_terms[m] == c8(m,r) for m in range(1,11))
    for length in durations:
        t = F(str(length))
        low, high = [0]*6,[0]*6
        ph = phases(t,k)
        for m in range(1,k+1):
            z = int(m*t*D)
            assert F(z,D)==m*t
            a,b = pi*pi-z*z,4*pi*pi-z*z
            assert min(abs(a),abs(b))*100 > D**2
            f = abs((4*scale*pi**4*ph[m][1])//(z*a*b))
            x,y = max(0,f-2)**2,(f+2)**2
            w = [c8(m,1),2*m*c8(m,1),2*m*c8(m,4)]+[2*m*row.get(m,0) for row in weights]
            for j,weight in enumerate(w):
                low[j] += x*weight
                high[j] += y*weight
        assert k*t > 10
        p_tail = 16000/(t**10*k**5)
        w_tail = 40000/(t**10*k**4)
        def parseval(p):
            w2 = (2*p/t)**2
            return p*(16*w2*w2-40*w2)/(256*9*t)
        row = dict(T=length)
        def decimal(n):
            return f"{n//10**5}.{n%10**5:05d}"
        for j,(name,tail) in enumerate(zip(('P1','W1','W4','M3_W1','M4_W1','M4_W4'),
                                          (p_tail,w_tail,w_tail,0,0,0))):
            lo,hi = F(low[j],8*scale**2), F(high[j],8*scale**2)+tail
            if j == 0:
                assert lo <= parseval(pi_lo) <= parseval(pi_hi) <= hi
            row[name+'_lo'] = decimal(math.floor(10**5*lo))
            row[name+'_hi'] = decimal(math.ceil(10**5*hi))
        yield row


def check_clock():
    # At any g from zero through 1/15, M <=4.
    g = F(1,15)
    for M in (3,4):
        v = F(M*(M+1),4)
        a = 1-12*g*v*v/U
        assert a >= F(1,2)
        # U(a*q^2/2-q) <= E implies q<9/2 for E<19.
        q = F(9,2)
        assert a*q > 1 and U*(a*q*q/2-q)>19
        assert U*q == 180 and U/2 < 180
    assert F(3,2)*g*F(3,10) == F(3,100)


def save(file,rows):
    rows = list(rows)
    dest = root/file
    s = io.StringIO()
    out = csv.DictWriter(s,rows[0],lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
    if '--write' in sys.argv:
        dest.write_text(s.getvalue())
    if file=='filter_recoil.csv':
        with dest.open() as old:
            for a,b in zip(rows,csv.DictReader(old),strict=True):
                for col,value in a.items():
                    if isinstance(value,str):
                        assert value==b[col]
                    else:
                        assert math.isclose(value,float(b[col]),abs_tol=1.e-10,rel_tol=1.e-10)
    else:
        assert s.getvalue()==dest.read_text()
    print(file,len(rows),'matched')


if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--write']):
        raise SystemExit('Run python3 -IB filter.py [--write]')
    check_clock()
    save('filter_recoil.csv',recoil())
    save('filter_vacuum.csv',vacuum())
    save('filter_floor.csv',sweep())

"""Independent retarded-grid replay. Use --refine for all three grids."""
from concurrent.futures import ThreadPoolExecutor
from csv import reader
from math import exp, isfinite, pi, sin
from pathlib import Path
from subprocess import check_output, run
from sys import argv
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
meshes = [(900,8,240),(1800,12,480),(2700,16,720)]
crossings = [.011740,.011749,.011760,.06280,.06295]


def command(s):
    if s<=.52 or s>=.697:
        return 0.
    if .60<=s<=.635:
        return 1.
    return sin(pi*((s-.52)/.16 if s<.60 else (.697-s)/.124))**4


def integral(tau,s):
    """Simpson integration in lag units, splitting at each command join."""
    if tau==0:
        return command(s)
    ends = [0]+[(s-x)/tau for x in (.697,.635,.60,.52) if 0<(s-x)/tau<38]+[38]
    total = 0.
    for a,b in zip(ends,ends[1:]):
        # Skip intervals where we know the integrand vanishes.
        if command(s-tau*(a+b)/2)==0:
            continue
        n = 2400
        dt = (b-a)/n
        def f(i):
            t = a+i*dt
            return exp(-t)*command(s-tau*t)
        total += dt/3*(f(0)+f(n)+sum((4 if i%2 else 2)*f(i) for i in range(1,n)))
    return total


def check_gate(exe):
    pairs = [(tau,s) for tau in (0,.001,.005,.011749,.06295,.16)
             for s in (.51,.52,.521,.57,.60,.62,.635,.66,.69,.697,.70,.8)]
    args = ''.join(f'{tau} {s}\n' for tau,s in pairs)
    values = check_output([exe,'--response'],input=args,text=True).split()
    diff = max(abs(float(v)-integral(t,s)) for v,(t,s) in zip(values,pairs,strict=True))
    print('Response checks and max absolute difference',len(pairs),diff,flush=True)
    assert diff<1e-9


def observe(exe,key):
    cmd = [exe,*map(str,key[:6])]
    if key[6]:
        cmd.append(str(key[6]))
    r = list(map(float,check_output(cmd,text=True).split()))
    assert len(r)==25 and all(map(isfinite,r)) and tuple(r[:6])==key[:6]
    return r[11],*r[16:]


def measures(v):
    early,late,r,heat,work,z,dm,da,dh,de = v
    assert 0<dm<2.1e-5 and 0<da<6e-9 and 0<dh<6e-7 and 0<de<6e-7
    assert 0<late<early and 0<work<heat
    assert abs((heat-work)*z**3/r-1)<1e-11
    return early,late,r,heat,work,z,r/z**3


def validate(rows):
    prev = None
    for n,mesh in enumerate(meshes):
        block = {(k[3],k[4],k[6]):measures(v) for k,v in rows.items() if k[:3]==mesh}
        keys = {(0.,0.,0)}|{(.004,t,0) for t in crossings}
        if n<2:
            keys |= {(.004,t,1) for t in (.01,.02,.04,.08)}
            keys |= {(.004,t,0) for t in (0.,.001,.005,.01,.02,.04,.08,.12,.16)}
            keys |= {(.004,t,j) for t in (0.,.005) for j in (2,3)}
            keys |= {(.004,0.,4),(.004,0.,5)}
            keys |= {(.005,t,0) for t in (.005,.007,.008,.01)}
        assert set(block)==keys
        control = block[0.,0.,0]
        contrast = {k:[a/b-1 for a,b in zip(v,control,strict=True)] for k,v in block.items()}
        if prev is not None:
            error = max(abs(a-b) for k,v in contrast.items() for a,b in zip(v,prev[k],strict=True))
            print('Mesh and largest change in normalized contrast',mesh,error,flush=True)
            assert error<(5e-6 if n==1 else 1e-8)
        prev = contrast
        low,middle,high,before,after = [contrast[.004,t,0] for t in crossings]
        assert low[2]>3e-7 and low[6]>8e-7
        assert middle[2]<-1.8e-7 and middle[6]>2.7e-7 and middle[5]<-1.6e-7
        assert high[2]<-8e-7 and high[6]<-3e-7
        assert before[1]>1.3e-5 and after[1]<-1.6e-5
        for (d,t,delay),v in contrast.items():
            if d>0:
                assert v[0]<0 and v[3]<0 and v[4]<0
        if n<2:
            for tau in (0.,.005):
                assert contrast[.004,tau,2][1]>.005
                assert contrast[.004,tau,3][1]<-.03
            assert contrast[.004,0.,4][1]<-.00059 and contrast[.004,0.,5][1]>.00043
            assert contrast[.004,0.,0][1]<.0568242627433
            assert contrast[.005,.008,0][1]<.0568242627433<contrast[.005,.007,0][1]
            assert contrast[.004,.04,1][1]<-.0039<0<.008<contrast[.004,.04,0][1]
            assert contrast[.004,.08,1][1]<-.05
            assert all(contrast[.004,t,0][1]<0 for t in (.08,.12,.16))


def main():
    if not __debug__ or argv[1:] not in ([],['--refine']):
        raise SystemExit('Use python3 -IB grid.py [--refine]')
    with (root/'grid.csv').open() as f:
        table = reader(f)
        next(table)
        data = {tuple(map(int,row[:3]))+tuple(map(float,row[3:6]))+(int(row[6]),):tuple(map(float,row[7:]))
                for row in table}
    assert len(data)==64 and all(k[5]==.125 for k in data)
    validate(data)
    keys = [k for k in data if k[:3]==meshes[0] or '--refine' in argv]
    with TemporaryDirectory() as folder:
        exe = Path(folder)/'grid'
        run(['g++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
             '-Wall','-Wextra','-Werror',str(root/'grid.cpp'),'-o',exe],check=True)
        check_gate(exe)
        with ThreadPoolExecutor(2) as pool:
            for key,v in zip(keys,pool.map(lambda k:observe(exe,k),keys),strict=True):
                diff = max(abs(x/y-1) for x,y in zip(measures(v),measures(data[key]),strict=True))
                assert diff<1e-9
                data[key] = v
    validate(data)
    print('Verified grid rows and replayed cases',len(data),len(keys))


if __name__=='__main__':
    main()

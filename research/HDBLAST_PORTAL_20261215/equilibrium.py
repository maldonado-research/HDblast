"""Test a zero chemical potential equilibrium limit and quantify a scale correction."""
import argparse
import csv
import io
import math
from pathlib import Path
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
NU = 4/7*10.75*(10.75/106.75)**(1/3)
P = math.pi
G = 5.1e-7
V = P**2*106.75/30

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def ref(row):
    return row['case']=='0-16384' and row['stretch']=='1' and abs(float(row['q0'])-1/3)<1e-10 and float(row['drag'])==.3

def state(z):
    def kernel(p):
        return 640/(2*P**2)*p*p/(math.exp(math.hypot(p,z))+1)
    rho = quad(lambda p:kernel(p)*math.hypot(p,z),0,100,epsrel=1e-12,epsabs=1e-13)[0]
    pres = quad(lambda p:kernel(p)*p*p/(3*math.hypot(p,z)),0,100,epsrel=1e-12,epsabs=1e-13)[0]
    return V/(V+rho),(4*V/3+rho+pres)/z**3

def save(name,keys,values,write):
    p=HERE/(name+'.csv')
    if write:
        with p.open('w',newline='') as f:
            c=csv.writer(f,lineterminator='\n')
            c.writerow(keys.split())
            c.writerows([v if isinstance(v,str) else format(v,'.12g') for v in row] for row in values)
    for r,row in zip(read(p),values,strict=True):
        assert list(r)==keys.split()
        for new,old in zip(row,r.values(),strict=True):
            assert new==old if isinstance(new,str) else math.isclose(float(old),new,rel_tol=2e-7,abs_tol=2e-10),(name,new,old)
    print("Verified",len(values),name)

def main(write):
    targets = (.5,.99)
    z1,z2 = [brentq(lambda z:state(z)[0]-x,.001,50) for x in targets]
    interval = math.log(state(z1)[1]/state(z2)[1])/3
    print("equilibrium T50, T99, e-folds",1/z1,1/z2,interval)
    source = read(HERE.parent/'HDBLAST_CROSSING_20261215'/'crossings.csv')
    initial, = [x for x in source if ref(x)]
    m=float(initial['mass_GeV'])
    delta=NU*float(initial['hidden'])/float(initial['U_star'])**2
    base, = [r for r in read(HERE.parent/'HDBLAST_SEQUENCE_20261215'/'late.csv')
             if ref(r) and r['start']=='20' and r['model']=='sweep']
    assert abs((G*2.435e18/m)**2*24*P**2/160/float(base['beta'])-1)<1e-10
    def calc(config):
        j,eta,mode = config
        args = [j,.01,eta,mode,20,base['hidden_start'],base['beta'],7,2,'fine']
        out = subprocess.check_output([binary,*map(str,args)],text=True)
        t=np.loadtxt(io.StringIO(out))
        assert t.shape==(14*j+1,12)
        def crossing(v):
            i=np.where(t[:,3]<v)[0][-1]
            s=(v-t[i,3])/(t[i+1,3]-t[i,3])
            a=(1-s)*t[i]+s*t[i+1]
            assert abs(a[3]-v)<1e-11
            return a
        l,r=map(crossing,targets)
        dn=r[0]-l[0]
        shift=math.log(delta/t[-1,5])/4
        independent = float(base['n_start']) + math.log(float(base['start'])**2*G**2*t[-1,7]/
                                                        (float(initial['U_star'])**2*float(base['start'])**2))/4
        assert abs(shift-independent)<1e-10
        return [eta,mode,j,l[0],r[0],dn,interval,l[4],r[4],1/z1,1/z2,l[4]*m*.01,r[4]*m*.01,
                G*m*l[6],G*m*r[6],shift,math.exp(-shift)]
    with tempfile.TemporaryDirectory() as d:
        binary=Path(d)/'kinetics'
        subprocess.run(['g++','-O3','-std=c++17',HERE/'kinetics.cpp','-o',binary],check=True)
        with ThreadPoolExecutor(max_workers=3) as pool:
            output=list(pool.map(calc,product([64,128],[1e-10,1e-8,1e-6,1e-4],['vacuum','quantum','thermal'])))
    save("clock","eta channel steps n50 n99 duration duration_eq t50 t99 t50_eq t99_eq T50_GeV T99_GeV H50_GeV H99_GeV extra_expansion relative_frequency",output,write)
    # Bound matching for the different, inherited population case.
    cuts=[]
    for t in read(HERE/'trace.csv'):
        if int(t['passages'])!=64:
            continue
        u,=[x for x in source if all(x[k]==t[k] for k in ['case','stretch','drag','q0'])]
        lower=math.sqrt(float(u['hidden'])*(1+NU/float(t['flash_max'])))/float(t['a_max'])**2
        assert lower>100*G
        for q in (20,50,100):
            bound=float(t['flash_max'])*(1+q*G+(q*G)**2)
            assert bound<.067454
            cuts.append([t['case'],t['stretch'],t['q0'],q,lower,bound])
    assert len(cuts)==120
    save("match","case stretch q0 start y65_min final_upper",cuts,write)
    print("Maximum conditional excess",max(r[-1] for r in cuts))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)

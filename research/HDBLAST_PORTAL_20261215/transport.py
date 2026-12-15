"""Build the late kinetic calculation in a temporary directory and check the tables."""
import argparse
import csv
import io
import itertools
import math
from pathlib import Path
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / "HDBLAST_SEQUENCE_20261215" / "late.csv"
G = 5.1e-7
N = 160
GS = 106.75
BNU = (4/7)*10.75*(10.75/GS)**(1/3)
ETAS = (1e-10, 1e-8, 1e-6, 1e-4)
MODES = ('vacuum', 'quantum', 'thermal')
CASES = list(itertools.product(ETAS, MODES))

def post_cut(q, ts, eta, mu, field, gas, beta, mode):
    # theorem.md in units of the nonhidden energy at the cut.
    z = ts
    assert 0 < z < .025 and q*beta < 1-4*mu**2
    kappa = math.sqrt(1-4*mu**2)
    s = 1-1.5*z
    xi = math.sqrt(1-s*s)
    u = s/z
    C = 1+4*z+12*z*z/xi
    F = 1
    if mode == 'thermal':
        C = 1/(-math.expm1(-.4))
        F = math.sqrt((1-.36*z*z)*(1-.04*z*z))*(1-.12*z*z)
    gamma = eta*mu/(q*G)
    cs, cp = kappa/(2*q), gamma*F/2
    assert min(cp, cs) > 1
    integ = sum(a/u**i for i,a in enumerate([1,4,12,24,24],1))
    gain = (4*N/(2*math.pi**2)*gamma*2*C/(z*xi**3) *30/(math.pi**2*GS)*
            (4/3)*math.exp(-min(600,u))*integ)
    if mode == 'vacuum':
        gain = 0
    js = (field + 2*(gas+gain)/kappa)/(cs-1)
    return js + (field+gas+js+gain)/(cp-1)

def row_values(row):
    return [format(float(v),'.12g') if not isinstance(v,str) else v for v in row]

def table(name, fields, rows, write):
    path = ROOT/(name+'.csv')
    if write:
        with path.open('w', newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(fields.split())
            w.writerows(map(row_values,rows))
    with path.open() as f:
        c = csv.reader(f)
        assert next(c)==fields.split()
        for i,(record,line) in enumerate(zip(c,rows,strict=True)):
            for label,stored,new in zip(fields.split(),record,line,strict=True):
                if isinstance(new,str):
                    assert stored==new
                else:
                    assert math.isclose(float(stored),new,rel_tol=2e-7,abs_tol=2e-10), (name,i,label,stored,new)
    print('Verified', len(rows), path.name)

def main(write):
    with SOURCE.open() as f:
        data = {int(r['start']): r for r in csv.DictReader(f) if r['case']=='0-16384'
                and r['stretch']=='1' and abs(float(r['q0'])-1/3)<1e-10 and r['model']=='sweep'}
    assert set(data)=={20,50,100}
    # log momentum range [-left, 14+right]. Main output uses 128 cells per e-fold.
    grids = [(j,7,2,20,.01) for j in (32,64,128)] + [(64,10,5,20,.01)]
    grids += [(64,7,2,start,.01) for start in (50,100)]
    grids += [(64,7,2,20,mu) for mu in (.00995,.01005)]
    configs = list(itertools.product(grids, CASES))
    def run(item):
        (j,l,r,start,mu),(eta,mode) = item
        row = data[start]
        args = [j,mu,eta,mode,start,row['hidden_start'],row['beta'],l,r]
        s = subprocess.check_output([binary,*map(str,args)],text=True)
        result = np.loadtxt(io.StringIO(s))
        assert result.shape==(113,12) and np.isfinite(result).all()
        return result
    with tempfile.TemporaryDirectory() as d:
        binary = Path(d)/'solve'
        subprocess.run(['g++','-O3','-Wall','-Wextra','-std=c++17',ROOT/'kinetics.cpp','-o',binary],check=True)
        with ThreadPoolExecutor(max_workers=3) as pool:
            runs = dict(zip(configs,pool.map(run,configs),strict=True))
    history, summary, refinement = [], [], []
    for (grid,case),t in runs.items():
        j,l,r,start,mu = grid
        eta,mode = case
        n,field,gas,vis,temp,delta,q,Y,gain,peak,occ,resid = t.T
        assert np.allclose(field+gas+vis,1,atol=3e-14,rtol=0) and np.min(t)>=0
        assert max(occ)<.5 and max(resid)<1e-9
        assert np.all(np.diff(Y) >= -1e-13*Y[:-1]) and np.max(np.diff(q))<0
        assert max(peak)<=5/3+1e-8 or mode!='thermal'
        beta = float(data[start]['beta'])
        w = start**2*float(data[start]['hidden_start'])
        assert np.allclose(q*q*np.exp(4*n),Y+w,rtol=2e-13,atol=0)
        assert np.allclose(delta*Y,BNU*w,rtol=2e-13,atol=0)
        tc = (90/(GS*math.pi**2)*N*beta/(24*math.pi**2))**.25
        assert np.allclose(temp,tc*(Y*vis)**.25/mu*np.exp(-n),rtol=2e-13,atol=0)
        assert vis[-1]>.9999999
        cut = post_cut(q[-1],tc*Y[-1]**.25/mu*math.exp(-14),eta,mu,field[-1],gas[-1],beta,mode)
        # Avoid implying exact zero truncation error where occupations underflow.
        assert cut < 1e-10
        def last_crossing(v):
            idx = np.where(vis<v)[0][-1]
            return n[idx]+(v-vis[idx])*(n[idx+1]-n[idx])/(vis[idx+1]-vis[idx])
        half, ninety = last_crossing(.5), last_crossing(.99)
        summary.append([*case,*grid,half,ninety,peak[-1],vis[32],vis[64],vis[96],
                        delta[-1],Y[-1],gain[-1]/Y[-1],occ[-1],q[-1],temp[-1]])
        if grid==grids[2]:
            history.extend([*case,*row[:6]] for row in t[:97])
            print(mode,eta,'n50,99, peak,delta',half,ninety,peak[-1],delta[-1])
        if grid in [grids[0], grids[1], grids[3]]:
            ref = runs[(grids[2] if j==64 and l==7 else grids[1],case)]
            metrics = [max(abs(vis-ref[:,3])),max(abs(gas-ref[:,2])),
                       abs(peak[-1]/ref[-1,9]-1), abs(delta[-1]/ref[-1,5]-1)]
            refinement.append([*case,j,l,*metrics])
    print('Largest changes by grid')
    for j,l in [(32,7),(64,7),(64,10)]:
        print(j,l,np.max([r[-4:] for r in refinement if r[2:4]==[j,l]],axis=0))
    table("history","eta channel n field gas visible temp excess",history,write)
    table("runs","eta channel steps left right start mu n50 n99 peak visible4 visible8 visible12 excess comoving net_refill incoming q_end temp_end",summary,write)
    table("grids","eta channel steps left visible_change gas_change peak_rel excess_rel",refinement,write)

if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--write',action='store_true')
    main(p.parse_args().write)

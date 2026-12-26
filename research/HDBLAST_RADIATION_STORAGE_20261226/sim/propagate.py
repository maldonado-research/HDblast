"""Add two radiative residence times to the published source-label solver."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
from math import isfinite, fsum
from pathlib import Path
from subprocess import check_output, run
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
base = here.parent.parent/'HDBLAST_CAUSAL_STEERING_20261226'
names = {0:'control',2:'A',3:'B',4:'short_A',5:'short_B'}
columns = 'time order density_nodes angles resolution mode shift flux input work stored z slow fast'.split()


def compile_solver(folder):
    src = (base/'rays.cpp').read_text()
    assert hashlib.sha256(src.encode()).hexdigest()=='676e3fe42bcd4003d20948cb16f5266916a46ebdc60334bdd6cce3dd40073966'
    def replace(old,new):
        nonlocal src
        assert src.count(old)==1,old
        src = src.replace(old,new)
    def block(left,right,new):
        replace(src[src.index(left):src.index(right,src.index(left))],new)
    replace('struct Ray {',(here/'release.cpp').read_text()+'\nstruct Ray {')
    replace('a(angles)','a(angles*int(bins.size()))')
    block('        vector<double> move','            double t=0;',"""
        int size=bins.size();
        vector<Past> band((n+1)*size);
        for(int k=0;k<size;++k) for(int i=0;i<=n;++i){
            double r=past(i*ds,bins[k]),S=sigma(r),h=delta*response(r);
            band[k*(n+1)+i]={floor_q+pow(h*(2-h),1.5),
                               width*1.01*S*(g-8*S)/(4000*pow(S/.10278215,2.5))};
        }
        double total=0;
        for(int j=0;j<a;++j){
            auto [u,w]=node(j/size,angles);
            w*=bins[j%size].weight;
            total+=w;
""")
    block('                double h=move','                double L=',"""
                auto entry=band[(j%size)*(n+1)+i];
                double q=entry.q0+u*entry.width;
""")
    replace('if(argc!=9)','if(argc!=11)')
    replace('    Run trial(', '    lifetime=stod(argv[9]);setup(stoi(argv[10]));\n    Run trial(')
    targets = ['.002']+['t1+('+str(i)+'/100.)' for i in range(-100,126)]
    replace('{.002,t1-1,t1,t1+1}','{'+','.join(targets)+'}')
    path = folder/'run.cpp'
    path.write_text(src)
    run(['g++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
         '-Wall','-Wextra','-Werror',path,'-o',folder/'run'],check=True)


def solve(exe,case):
    t,order,n,a,res,k = case
    args = [n,a,res,.004 if k else 0,.005 if k in (2,3) else 0,.125,k,.8,t,order]
    output = check_output([exe,*map(str,args)],text=True)
    data = [list(map(float,s.split())) for s in output.splitlines()][1:]
    assert len(data)==226
    for j,r in enumerate(data):
        assert len(r)==24 and all(map(isfinite,r))
        assert abs(r[5]-3.671418026706-(j-100)/100)<1e-11
        assert r[18]>.46 and r[19]>.98 and 0<r[15]<=r[16]<.7
        assert abs(r[17])<2e-6 and r[20]<8e-7 and r[21]<3e-9
        assert abs(r[22]-r[12])<4e-7 and r[23]<.002
        if j:
            assert r[6]>0 and abs(r[7]/r[6]-1)<1e-5
        assert abs(r[8]/r[14]**3-r[13])<1e-12
    rows = []
    for i in range(126):
        r = data[i+100]
        flux = fsum(b[6] for b in data[i+1:i+101])
        rows.append([*case,(i-100)/100,flux,r[12],r[11],r[13],r[14],r[15],r[16]])
    print('Computed',case,rows[100][7],flush=True)
    return rows


def batch(cases):
    with TemporaryDirectory() as temp, ThreadPoolExecutor(2) as pool:
        folder = Path(temp)
        compile_solver(folder)
        return [r for block in pool.map(lambda case:solve(folder/'run',case),cases) for r in block]


def output(name,rows):
    with Path(name).open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(columns)
        w.writerows(rows)

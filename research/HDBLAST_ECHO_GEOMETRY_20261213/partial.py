"""Interval replay for partial echoes and the optical coefficients on whole time windows."""
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
from fractions import Fraction as F
import runpy
import struct
import subprocess
import csv
import io
import sys
import math

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")
root=Path(__file__).resolve().parent
prior=root.parent/'HDBLAST_FINITE_CHANNEL_20261213'
ranges=[(-300,-299),(299,300),(-316,-310),(310,316),(-1000,-1000),(0,0),(1000,1000)]


def instrument():
    """Keep the verified integrator unchanged except for interval echoes and measuring tubes."""
    source=(prior/'enclose.cpp').read_bytes()
    assert sha256(source).hexdigest()=='52e87061d36d5332c8588932e7be705d90b03015fa43d798538f2bc77543e986'
    s=source.decode()
    for old,new in (
        ("int R=0;", "I R;\n"+(root/'windows.inc').read_text()),
        ("int sign=1;", "I sign(1);"),
        ("k<=6 && R", "k<=6"),
        ("sign*=-R;", "sign=sign*(-R);"),
        ("s.R=atoi(argv[7]);", "s.R=I(atoi(argv[7]),atoi(argv[9]))/1000;"),
        ("s.error=atoi(argv[9])?1.000001e-6:0;", "s.error=0;"),
        ("abs(s.R)<=1", "s.R.size()<1.00001 && abs(atoi(argv[7]))<=1000 && abs(atoi(argv[9]))<=1000"),
        ("if(s.R)for", "for"),
        ("s.after=true;", "s.after=true; s.prepare();"),
        ("slopeIntegral=slopeIntegral+", "for(auto &win:windows)win.include(now,L,H,V,u,r);\n        slopeIntegral=slopeIntegral+"),
        ("for(auto &q:samples){", "for(auto &win:windows)win.report(x);\n            for(auto &q:samples){")):
        assert s.count(old)==1
        s=s.replace(old,new)
    return s


def outward(x,upper=False):
    # 12 decimal places, using exact binary input fractions
    n=10**12
    m=(math.ceil if upper else math.floor)(F(x)*n)
    sign='-' if m<0 else ''
    return f'{sign}{abs(m)//n}.{abs(m)%n:012}'


def calc(exe,case,row,lo,hi,rounded,ref):
    a,h=row['first_state'][:2]
    points=row['incident']
    data=[a,h]+[t for pair in points for t in pair]
    args=[len(points)-1,80,1000,ref,80,1000,lo,2000,hi,ref]
    run=subprocess.run([str(exe),*map(str,args)],input=struct.pack(f'={len(data)}d',*data),
                       stdout=subprocess.PIPE,check=True)
    info={}
    for line in run.stdout.decode().splitlines():
        key,*vals=line.split()
        assert key not in info
        info[key]=list(map(float,vals))
        assert all(map(math.isfinite,info[key]))
    assert info['end'][1]<-.013058 and info['gate'][0]<.03
    assert info['bounds'][6]<15.5 and info['bounds'][0]>4.2
    kind='turn' if hi<0 else 'blocked'
    assert kind in info
    key=dict(case=case,R_min=lo/1000,R_max=hi/1000,refinement=ref)
    r=dict(**key,outcome=kind)
    if kind=='turn':
        l,h,al,b,u,v,c,d,p,q,dl,du=info[kind]
        assert 4<l<h<7.4 and .970<al<b<.975 and dl>0
        if lo>-1000:
            assert 5.9<l and b<.973 and u>0
        else:
            assert v<0
        r.update(t_min=rounded(l),t_max=rounded(h,True),alpha_min=rounded(al),
                 alpha_max=rounded(b,True),u_min=rounded(u),u_max=rounded(v,True),
                 Hdot_min=rounded(dl))
    else:
        l,h,x,y,p,q,pk,mgn,v=info[kind]
        assert mgn>0 and h<8 and x<=y<0
        r.update(t_max=rounded(h,True))
    records=[]
    for name,values in info.items():
        if not name.startswith('window'):
            continue
        left,right=map(int,name.removeprefix('window').split('_'))
        win=dict(**key,s0=left/100,s1=right/100,a0=a)
        assert len(values)==10
        for tag,lower,upper in zip(('A','M','a','B','Q'),values[::2],values[1::2]):
            assert lower<=upper
            win[tag+'_min']=outward(lower)
            win[tag+'_max']=outward(upper,True)
        records.append(win)
    assert len(records)==61
    return r,records


def table(name,rows):
    out=io.StringIO()
    writer=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    target=root/name
    if sys.argv[1:]==['--write']:
        target.write_text(out.getvalue())
    else:
        assert len(sys.argv)==1
    assert target.read_text()==out.getvalue(), name


def main():
    rows=[]
    windows=[]
    with TemporaryDirectory() as tmp:
        dest=Path(tmp)
        cpp=dest/'partial.cpp'
        cpp.write_text(instrument())
        exe=dest/'check'
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
                        '-Wall','-Wextra',str(cpp),'-o',str(exe)],check=True)
        lib=runpy.run_path(str(prior/'enclose.py'))
        data=lib['read_data']()
        for ref in (1,2):
            for lo,hi in ranges:
                for case in sorted(data):
                    r,records=calc(exe,case,data[case],lo,hi,lib['rounded'],ref)
                    rows.append(r)
                    windows.extend(records)
                print('Checked',ref,lo,hi,flush=True)
    assert len(rows)==56 and len(windows)==3416
    table('partial.csv',rows)
    table('windows.csv',windows)
    print('Verified 28 cases at two resolutions, each with 61 optical windows.')


if __name__=='__main__':
    main()

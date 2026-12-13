"""Replay the differential inclusions, including parameter intervals and strict margins."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import csv
import io
import json
import math
import struct
import subprocess
import sys

if not __debug__:
    raise SystemExit("Run without -O.")

HERE = Path(__file__).resolve().parent


def read_data():
    with ZipFile(HERE.parent/'HDBLAST_PAIR_SOURCE_20261213'/'previous'/'inputs.zip') as z:
        raw = z.read('base/input.json')
    assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
    d = json.loads(raw)['inputs']
    assert set(d) == {f'{s}-{n}' for s in [0, 1] for n in [8192, 16384]}
    for row in d.values():
        a,h,p,u = row['first_state'][:4]
        residual = F(h)**2 + 1/F(a)**2 - F(row['crossings']['contact']['mass'])/F(a)**4
        assert F('2.19e-18') < residual < F('2.20e-18')
        assert p == u == 0 and F('4.699') < F(a) < F('4.7') and -.000046 < h < -.000045
        assert all(q[0] < r[0] for q,r in zip(row['incident'],row['incident'][1:]))
    return d


def rounded(x, upper=False):
    # Six decimal places with outward rounding of the round-tripped binary endpoints.
    scaled = F(x)*10**6
    return f"{(math.ceil(scaled) if upper else math.floor(scaled))/10**6:.6f}"


# Test values in thousandths. The third column is the lower impedance.
BOXES = [('gentle',50,50,999,1001), ('steeper',79,81,990,1010),
         ('point50',50,50,1000,1000), ('point80',80,80,1000,1000)]
# Use one long line as a reference. Either far end stays outside the
# causal interval of the corresponding ideal line.
ENDS = [('fixed',-1,2000), ('free',1,2000), ('long',0,10000)]
TIMES = [25,200,225,250,325]


def enclose(exe, case, row, box, end):
    name,m,n,z,w = box
    label,R,delay = end
    a,h = row['first_state'][:2]
    pairs = row['incident']
    seq = [a,h]+[v for pair in pairs for v in pair]
    packed = struct.pack(f'={len(seq)}d',*seq)
    args = [len(pairs)-1,m,z,1,n,w,R,delay,1,1]
    proc = subprocess.run([str(exe),*map(str,args)],input=packed,stdout=subprocess.PIPE,check=True)
    info = {}
    for line in proc.stdout.decode().splitlines():
        tag,*fields = line.split()
        assert tag not in info
        info[tag] = list(map(float,fields))
        assert all(math.isfinite(x) for x in info[tag])
    kind = 'turn' if label=='fixed' or (label=='long' and m==50) else 'blocked'
    assert set(info)=={'end','gate','bounds',kind}|{'snap'+str(i) for i in TIMES}
    assert F(info['end'][1]) < F('-.013058') and info['gate'][0]<.03
    key = dict(test=name,case=case,channel=label)
    result = dict(**key,m_min=m/1000,m_max=n/1000,z_min=z/1000,z_max=w/1000,
                  D=delay//1000,outcome=kind)
    sl,sr,el,er,al,ar,limit = info['bounds']
    assert 3.25<sl<=sr and limit<15.5
    result.update(s_min=rounded(sl),s_max=rounded(sr,True),slope_integral_max=rounded(limit,True))
    if R:
        assert sl>2 and 1.97<al<=ar<1.99
        result.update(echo_min=rounded(al),echo_max=rounded(ar,True))
    else:
        assert sr<10 and al==ar==0
    if kind=='turn':
        t0,t1,a0,a1,u0,u1,r0,r1,p0,p1,d0,d1 = info[kind]
        assert 3<t0<t1<6 and d0>0 and p0>0
        # Intersect with positivity. For the fixed end the static
        # strain term survives in both finite oscillator conventions.
        lower = max(F(el),F(0))
        if R==-1:
            lower = max(lower,F(z,delay)*F(p0)**2)
        assert 0<lower<F(er)
        result.update(t_min=rounded(t0),t_max=rounded(t1,True),
                      alpha_min=rounded(a0),alpha_max=rounded(a1,True),
                      phi_min=rounded(p0),phi_max=rounded(p1,True),
                      u_min=rounded(u0),u_max=rounded(u1,True),
                      E_min=rounded(lower),E_max=rounded(er,True),
                      Hdot_min=rounded(d0),Hdot_max=rounded(d1,True))
    else:
        _,t1,h0,h1,_,_,_,margin,_ = info[kind]
        assert t1<9 and -.03<h0<=h1<0 and margin>0
        result.update(t_max=rounded(t1,True),H_min=rounded(h0),H_max=rounded(h1,True))
    samples = []
    for i in TIMES:
        l,h,a,b,j,k = info['snap'+str(i)]
        samples.append(dict(**key,s=i/100,E_min=rounded(l),E_max=rounded(h,True),
                            phi_min=rounded(a),phi_max=rounded(b,True),
                            u_min=rounded(j),u_max=rounded(k,True)))
    return result, samples


def check_csv(name,rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    buf = io.StringIO()
    writer = csv.DictWriter(buf,fieldnames=fields,lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    data = buf.getvalue()
    if sys.argv[1:]==['--write']:
        (HERE/name).write_text(data)
    assert (HERE/name).read_text()==data


if __name__ == '__main__':
    assert sys.argv[1:] in ([],['--write'])
    assert struct.calcsize('d')==8 and sys.float_info.mant_dig==53
    rows = read_data()
    events,snapshots = [],[]
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'check'
        subprocess.run(['g++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
                        '-Wall','-Wextra',str(HERE/'enclose.cpp'),'-o',str(exe)],check=True)
        for box in BOXES:
            for end in ENDS:
                print('Checking',box[0],end[0],flush=True)
                for case in sorted(rows):
                    event,samples = enclose(exe,case,rows[case],box,end)
                    events.append(event)
                    snapshots.extend(samples)
    assert len(events)==48 and len(snapshots)==240
    check_csv('events.csv',events)
    check_csv('snapshots.csv',snapshots)
    print('Replayed 48 channel enclosures and 240 snapshots.')

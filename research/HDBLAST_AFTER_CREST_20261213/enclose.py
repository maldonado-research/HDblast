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
# Endpoints for m and Gamma in thousandths, then subdivisions of each input segment.
# "entry" is a handoff to decay.py, not an event found by extrapolating the tube.
DESIGN = [
    ("low", 45, 55, 0, 50, 1, "blocked"),
    ("middle", 45, 55, 900, 1100, 1, "turn"),
    ("split", 45, 55, 2000, 2000, 4, "split"),
    ("steep", 120, 125, 950, 1050, 1, "blocked"),
    ("reference", 50, 50, 1000, 1000, 3, "turn"),
    ("descent", 80, 80, 1000, 1000, 1, "blocked"),
    *[(f"rate{g}", 80, 80, g, g, 1, "turn") for g in (1300, 1420, 1430, 1440)],
    *[(f"entry{g}", 80, 125, g, g+50, 1, "entry") for g in range(750, 1000, 50)]
]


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


def run(binary, case, row, cfg):
    key,m1,m2,g1,g2,sub,expect = cfg
    if expect == 'split':
        expect = 'turn' if case.startswith('0') else 'blocked'
    a,h = row['first_state'][:2]
    points = row['incident']
    seq = [a,h]+[x for pair in points for x in pair]
    packed = struct.pack(f'={len(seq)}d', *seq)
    command = [str(binary), *map(str,[len(points)-1,m1,g1,sub,m2,g2,int(expect=='entry')])]
    proc = subprocess.run(command, input=packed, stdout=subprocess.PIPE, check=True)
    info = {}
    for line in proc.stdout.decode().splitlines():
        tag,*fields = line.split()
        assert tag not in info
        info[tag] = list(map(float,fields))
        assert all(math.isfinite(x) for x in info[tag])
    assert info["end"][1] < -.013058 and info["end"][3] < .65*.0012
    item = dict(test=key,case=case,m_min=m1/1000,m_max=m2/1000,
                gamma_min=g1/1000,gamma_max=g2/1000,substeps=sub,outcome=expect)
    if expect == 'entry':
        assert set(info)=={'end','gate'}
        t,hlo,hhi,pl,pr,ul,ur,_ = info['gate']
        assert t < .021 and -.01857 < hlo <= hhi < -.013401
        assert F(pl)>=F('.00123') and pr < .001249 and .014001 < ul <= ur < .02999
        item.update(t_max=rounded(t,True),H_min=rounded(hlo),H_max=rounded(hhi,True),
                    phi_min=rounded(pl),phi_max=rounded(pr,True),
                    u_min=rounded(ul),u_max=rounded(ur,True))
    elif expect == "turn":
        assert set(info)=={'end','gate','turn'}
        start,end,l,r,ul,ur,fl,fr,pl,pr,dl,dr = info['turn']
        assert 2.72817 < start < end < 6 and .9401 < l < r < .98310 and dl>0
        assert 0<fl<=fr and 0<ul<=ur and pl>.00123
        item.update(t_min=rounded(start),t_max=rounded(end,True),alpha_min=rounded(l),
                    alpha_max=rounded(r,True),u_min=rounded(ul),u_max=rounded(ur,True),
                    rho_min=rounded(fl),rho_max=rounded(fr,True),phi_min=rounded(pl),
                    phi_max=rounded(pr,True),Hdot_min=rounded(dl),Hdot_max=rounded(dr,True))
    else:
        assert set(info)==({'end','blocked'} if key=='split' else {'end','gate','blocked'})
        _,end,hlo,hhi,pl,pr,peak,margin,ur = info['blocked']
        assert end<9 and -.03<hlo<=hhi<0 and margin>0
        if key=='split':
            assert peak<.001184 and ur<0 and end<.048 and pr < .00005
            item.update(peak_upper=rounded(peak,True))
        item.update(t_max=rounded(end,True),H_min=rounded(hlo),H_max=rounded(hhi,True),
                    phi_min=rounded(pl),phi_max=rounded(pr,True))
    return item


def summary(items):
    fields = "test case m_min m_max gamma_min gamma_max substeps outcome t_min t_max alpha_min alpha_max H_min H_max phi_min phi_max u_min u_max rho_min rho_max Hdot_min Hdot_max peak_upper".split()
    result = io.StringIO()
    writer = csv.DictWriter(result, fieldnames=fields,lineterminator="\n")
    writer.writeheader()
    writer.writerows(items)
    return result.getvalue()


if __name__ == '__main__':
    assert struct.calcsize('d')==8 and sys.float_info.mant_dig==53
    rows = read_data()
    out = []
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'check'
        subprocess.run(['g++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
                        '-Wall','-Wextra',str(HERE/'enclose.cpp'),'-o',str(exe)],check=True)
        for cfg in DESIGN:
            group = [run(exe, case, rows[case], cfg) for case in sorted(rows)]
            print(cfg[0], [r['outcome'] for r in group],flush=True)
            out.extend(group)
    assert len(out) == 60
    data = summary(out)
    if sys.argv[1:] == ['--write']:
        (HERE/'enclosures.csv').write_text(data)
    else:
        assert len(sys.argv)==1
    assert (HERE/'enclosures.csv').read_text()==data
    print("Replayed 60 interval calculations, including 20 entries for decay.py.")

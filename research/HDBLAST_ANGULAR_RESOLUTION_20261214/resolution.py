"""Necessary angular resolution for an early, high-contrast feature on S^3."""
from csv import DictReader, DictWriter
from hashlib import sha256
from pathlib import Path

HERE=Path(__file__).resolve().parent

def bounds():
    data=HERE.parent/'HDBLAST_ECHO_GEOMETRY_20261213'/'reach.csv'
    assert sha256(data.read_bytes()).hexdigest()=='3d6467465dc25a1b4f92b545816683e8df8cc93c2b367f273c6ecdb1f0ffdf24'
    result=[]
    for r in DictReader(data.read_text().splitlines()):
        if r['s0']!='3.4':
            continue
        assert r['s1'] in ['3.5','3.9']
        site='near' if r['s1']=='3.5' else 'far'
        u=r['gain_max_nrad']
        assert len(u.split('.')[1])==6
        f=int(u.replace('.',''))  # integer femtoradians
        def enough(n):
            return 400*(n*f)**3>=279*10**45
        lo,hi=0,1
        while not enough(hi):
            hi*=2
        while hi-lo>1:
            n=(lo+hi)//2
            if enough(n):
                hi=n
            else:
                lo=n
        assert enough(hi) and not enough(hi-1)
        # Round the restricted squared-norm fraction upwards at N=256.
        # Use pi > 3.14159265358979. The output is in trillionths.
        pi_floor=314159265358979
        cap=((2*256+3)*f*10**11+pi_floor-1)//pi_floor
        result.append(dict(receiver=site,family=r['channel'],max_nrad=u,
                           minimum_degree=hi,norm_fraction_upper_trillionths=cap))
    assert len(result)==10
    return result

def check(write=False):
    path=HERE/'resolution.csv'
    rows=bounds()
    if write:
        with path.open('w',newline='') as f:
            writer=DictWriter(f,fieldnames=rows[0],lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    assert list(DictReader(path.read_text().splitlines()))==[
        {k:str(v) for k,v in r.items()} for r in rows]
    print('Verified ten angular resolution and concentration bounds.')

if __name__=='__main__':
    check()

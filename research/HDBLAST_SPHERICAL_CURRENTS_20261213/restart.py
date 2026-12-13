"""Check conditional restart bounds against the saved pure +12 event data."""
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path


ROOT = Path(__file__).resolve().parent
# Min and max elapsed conformal time, lower starting electric and magnetic
# amplitudes, upper ending electric amplitude. The hypotheses remain conditional.
ROWS = {
    'full0': (27280, 27300, '.01349', '8.96e-7', '.00199'),
    'full1': (25710, 25730, '.01345', '9.04e-7', '.00233'),
    'small0': (30080, 30100, '.01352', '8.89e-7', '.00151'),
    'small1': (28280, 28300, '.01350', '8.93e-7', '.00180'),
}
FLOORS = {
    'full0':  ('.151','55','.0159','.0154','.540'),
    'full1':  ('.130','55','.0152','.0156','.517'),
    'small0': ('.199','55','.0172','.0151','.576'),
    'small1': ('.167','55','.0164','.0153','.554'),
}
RHO = F('.7443')
GMIN,GMAX = F('1.68'),F('1.78')
AMIN,AMAX = F('4.69'), F('4.71')
LMIN,LMAX = 452540941,452540942
R6 = F('2.45')


def require(value,msg):
    if not value:
        raise ArithmeticError(msg)


def lower(z,odd):
    return sum(z**j/factorial(2*j+odd) for j in range(11))


def upper(z):
    ratio=z/(23*24)
    require(0<=ratio<1,'series tail')
    return lower(z,0)+z**11/factorial(22)/(1-ratio)


def bounds(name,events):
    t,u,ye,xe,ym=map(F,ROWS[name])
    for tag in (name,'wide'+name):
        case=events[tag]
        a,b,window=case['peak'],case['dip'],case['between']
        dt=b['s']-a['s']
        require(0<b['y12']<=ym<ye<=a['y12'] and a['x12']>=xe,tag+' fields')
        require(GMIN<=window['ming']<=window['maxg']<=GMAX,tag+' scalar')
        require(0<window['maxLocal']<F('.046'),tag+' cap')
        require(0<window['minalpha']<=window['maxalpha']<=1,tag+' radius')
        require(t<=dt/window['maxalpha']<=dt/window['minalpha']<=u,tag+' time')
    k12lo,k12hi=12/(AMAX*LMAX),12/(AMIN*LMIN)
    k14hi=14/(AMIN*LMIN)
    require(GMIN>k12hi+k14hi and R6**2>6,'comparison')
    r=GMIN-k12hi
    z=k12lo*r*t**2
    h=ye*lower(z,0)+xe*r*t*lower(z,1)
    m=upper(k14hi*GMAX*u**2)
    radiative=RHO*(h-ym)
    longitudinal=RHO*(ye-ym+xe*r*t)/R6
    deficit=(radiative-ym)/m
    jlo=ye-ym+xe*r*t
    cap=ym*(1+k14hi*GMAX*u**2/2)
    relative=RHO-cap/jlo
    result=(radiative,radiative/ym,longitudinal,deficit,relative)
    require(all(x>F(y) for x,y in zip(result,FLOORS[name],strict=True)),name+' floors')
    print(name,*(f'{float(x):.9f}' for x in result))
    return result


if __name__=='__main__':
    data=json.loads((ROOT/'results.json').read_text(),parse_float=F)
    source=ROOT/'base/base/input.json'
    if source.exists():
        inp=json.loads(source.read_text(),parse_float=F)
        require(LMIN<=inp['rate']<=LMAX,'clock')
        for pulse in range(2):
            a0=inp['inputs'][f'{pulse}-16384']['crossings']['contact']['a']
            require(AMIN<=a0<=AMAX,'contact')
    for key in ROWS:
        bounds(key,data)

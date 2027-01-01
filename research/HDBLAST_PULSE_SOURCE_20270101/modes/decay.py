"""Check open margins and arithmetic for the continuous late-time gain bound."""
from csv import DictReader
from math import atanh, exp, log, sqrt
from pathlib import Path


def check():
    with Path(__file__).with_name('crossings.csv').open(newline='') as f:
        rows = [{k: float(v) for k, v in row.items()} for row in DictReader(f)]
    assert len(rows) == 514
    for width in (.05, .03):
        series = [r for r in rows if r['f'] == width]
        start, end = series[0], series[-1]
        assert end['half_cycles'] == 256 and 190 < end['t'] < 500
        k = .25*exp(-2*end['N'])
        rho = end['scalar']+end['radiation']
        assert end['scalar'] < 7e-6 and end['radiation'] > 1e-5 and k < 3e-57
        # An upper mass of 8 covers either post-pulse mass.
        assert rho*(rho+2)+8*k*k < .011**2
        assert 2*exp(start['N']-end['N']) < .21
        print('f', width, 'cut time', end['t'], 'H', end['H'], 'max p/M',
              2*exp(start['N']-end['N']))
    assert 310*.011 < 3.5 and 3e-57*exp(7) < 2e-5
    assert atanh(sqrt(7e-6/.1)) < .009
    assert 80*(1-.009**2)**2 > 79 and 2*(1-.009**2) > 1.99
    assert .02/sqrt(79) + .001/79 < .003
    assert (.0398-.06*.011/sqrt(79))/1.003 > .039 and 1.003/.997 < 1.01
    assert 8.9 < sqrt(80-.05**2/4) and sqrt(.2/.03**2) < 15
    assert sqrt(1-.05**2/(4*80)) > .99999
    bound = (.25*log(1+(.21/.99999)**2) + 2*15*1.01*7e-6/(.99999*.1*.039)
             + ((9*.011+6*.05)*3.5/4+1.5*.011)/(2*8.9))
    assert bound < .086 and 1/sqrt(.99999)+(3*.011+.05)/(2*8.9) < 1.005
    assert 1.005**4*exp(2*.086) < 1.22
    print('log norm bound', bound, 'energy factor', 1.005**4*exp(2*.086))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()

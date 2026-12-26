"""Rational inequalities for the smooth preparation, using ports.py."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def test():
    p=run_path(str(Path(__file__).with_name('ports.py')))
    p['verify']()
    source=p['source']
    e,bl,gl,gh=(p[k] for k in ('e','bl','gl','gh'))
    # 0 <= effective age <= 0.05 on the launch ramp
    assert source(Q('.05'),800)[0]>Q('.192')
    assert p['initial_high']<Q('.203')
    j=Q('.205')
    alpha=e*(gh-8*Q('.192'))/(6*bl)
    assert alpha<Q('.24')
    assert 1-Q(5,2)*alpha>0
    high=16*Q('.203')-gl
    low=16*Q('.192')-gh-2*e*j/bl
    assert -Q('.70')<low<high<Q('.70')
    store=e*j/(6*bl)
    assert e/(6*bl)*(high+Q('.006'))<Q('.16')
    assert j+2*store*(Q('.70')+5*Q(22,7)+Q('.006'))<Q('1.73')
    # When the angle changes, the effective age is at least 0.47.
    assert source(Q('.47'),800)[4]>Q('1.66')
    ratio=e/(6*Q('1.66'))*(Q('.171')+Q('.0071')*(gh+2*e*j/Q('1.66')))
    assert ratio<Q('.036') and j*(1+2*ratio)<Q('.220')
    print('Smooth pressure, occupancy and local entropy margins passed.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    test()

"""Exact margins used to locate the optimal rise inside the exposure."""
from fractions import Fraction as Q
from math import factorial


def main():
    J = Q('.167')
    assert J/(1-Q('.002')*J) < Q('.168')
    v = Q('2.54')*Q('.168')
    n = 10
    partial = sum(v**j/factorial(j) for j in range(n+1))
    tail = v**(n+1)/factorial(n+1)/(1-v/(n+2))
    assert partial+tail-1 < Q('.54')
    assert 1-Q('.54') == Q('.46')
    print("Interior comparison margins passed")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

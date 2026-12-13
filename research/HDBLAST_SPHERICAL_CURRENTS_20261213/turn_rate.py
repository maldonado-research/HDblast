"""Bound angular variation on segments of the two-wave field interpolants."""
import json
from math import sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FLOOR = .03
WIDTH = 96.


def inspect(results):
    for profile, overlap in [('same',sqrt(22)),('apart',sqrt(2)*(10/11)**5)]:
        for pulse in '01':
            tag = 'main'+profile+pulse
            value = results[tag]['crossRate']
            rate = value*overlap/FLOOR**2
            error = (.5*WIDTH*rate)**2
            print(tag, 'cross rate', f'{value:.9g}', 'angular speed', f'{rate:.9g}',
                  'probability change',f'{error:.9g}')
            if not 0<rate<3.137e-5 or error>=2.268e-6:
                raise ArithmeticError(tag)


if __name__=='__main__':
    inspect(json.loads((ROOT/'results.json').read_text()))

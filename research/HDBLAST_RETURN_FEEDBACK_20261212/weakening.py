"""Rational checks for the two intervals in the coupling argument in weakening.md."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import runpy

A = F('4.7')
AMIN = F('4.69')
MINR = F('4.66')
EMIN = F('.978')
EMAX = F('.979')
CAP = F('.01323')
MASS = F('22.47')
EXCESS = F('.37632')
LOSS = F('.042681')/AMIN**3
GL, GH = F('1.64'), F('1.90')
T1 = F('.002')
ZSTAR = F('.0005')
DURATION = F('.00831')


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def envelopes(energy, lo, hi):
    m = F('9.38861968')
    k = F('.01272') * (2 + F('.01272'))
    R = F('.999') * A
    beta = A**2/(4*energy) + energy/R**2
    speed = hi(beta**2-1-R**2)
    plus = beta-2*energy/R**2+speed
    minus = beta-2*energy/R**2-speed
    require(EMIN < energy < EMAX and minus > F('2.546')
            and F('8.84') < (plus-F('1e-40'))/energy < plus/energy < F('8.86'),
            'Initial factors')
    require(A**2-F('1.5')*energy*plus > m and hi(1+1/(4*m))-1 < CAP
            and 1/(4*k)-m < EXCESS and A**2+EXCESS < MASS, 'Turn bounds')
    require(EXCESS/(4*minus) < F('.037') and F('.037')/(EMIN/2) < F('.076'),
            'Return energy')
    require(F('4.699')*(1-F('.02')*F('.010')) > AMIN and 1+CAP < F('1.014')
            and F('.000046')+(2*MASS/AMIN**4+6*(1+CAP)*CAP)*F('.010')
            + CAP+2*LOSS < F('.02'), 'Receiver speed')
    require(MASS/(2*EMIN)+(EMAX+F('.037'))/MINR**2 < 12
            and MINR < R-12*T1 < R+12*T1 < F('4.73'), 'Donor motion')
    require(EXCESS/(MINR**2 + MINR**4 - MASS) < F('.001'), 'Optical depth')
    require(F('4.73')/(EMIN/2)+48/MINR**3 < 11
            and F('8.86')+2/MINR**2 < F('8.96'), 'Clock derivatives')
    delta = F('.076')
    factor = (1+delta)*(F('8.84')-11*T1-2*F('8.96')*delta)
    require(factor*EMIN*F('.999')/(A*(1+CAP)) > GL
            and F('8.86')*EMAX/(AMIN*F('.98')) < GH, 'Clock envelopes')


def intervals(nodes, step, lo, hi):
    # Every endpoint in nodes encloses the remaining fraction X/E0.
    require(52*step==F('.00065') and 160*step==T1 and len(nodes)==161, 'Source grid')
    scale = 10**40
    def up(x):
        return F(x*scale//1+1, scale)

    def base(xmax):
        return GL*EMIN*(1-xmax**2)/A**3-LOSS

    tmax = zmax = F(0)
    for xmin, xmax in nodes[1:]:
        require(F('.5') <= xmin <= xmax <= 1, 'Source fractions')
        dt = up(step/(GL*xmin))
        energy = min(CAP, GH*EMAX*(1-xmin**2)*A**3/AMIN**6)
        tmax += dt
        zmax += dt*hi(2*energy)
    require(tmax < F('.00175') and zmax < F('.000211'), 'First displacement')
    signal = sum(hi(2*EMAX*step*(a[1]-b[0])/AMIN**3)
                 for a,b in zip(nodes[:52],nodes[1:53]))
    require(base(nodes[52][1]) > 2*(F('33.5')*signal)**2, 'Early coupling')
    floor = base(nodes[-1][1])
    def speed(z):
        x = z/F('.0012')
        return lo(2*(floor-F('.01272')*x*x*(3+2*x)))

    n = 400
    dz = (ZSTAR-zmax)/n
    exit_time = tmax+2*zmax/speed(zmax)
    kinetic = F(0)
    for i in range(1,n+1):
        w = speed(zmax+i*dz)
        require(w > F('.071'), 'Minimum speed')
        kinetic += dz*w
        exit_time += up(dz/w)
    duration = (T1+(DURATION-T1)/nodes[-1][1])/GH
    require(exit_time < F('.0074') < F('.0076') < duration, 'Ray timing')
    remainder = GH*EMAX*(nodes[-1][1]**2-F('.25'))/AMIN**3
    require(hi(remainder)+hi(LOSS-kinetic) < F('5.25')*lo(kinetic), 'Late coupling')
    require(F('33.5')/F('5.25') > 6, 'Required change')


def calculate(research):
    old = runpy.run_path(str(research/'HDBLAST_RESONANT_CAPTURE_20261212/constant/certificate.py'))
    require(old['SCALE']==10**40, 'Root precision')
    def read(name):
        return json.loads((research/name).read_bytes(), parse_float=F)
    data = read('HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json')
    rows = read('HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json')['rows']
    omega = read('HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json')['omega_high1']
    energy = data['retained_energy_unit']
    old['geometry'](energy, omega)
    lo, hi = old['lower_root'], old['upper_root']
    envelopes(energy, lo, hi)
    for name in ('center','half_positive'):
        row, = [x for x in rows if x['case']==name and x['grid']=='oct_mesh'
                and x['status']=='upper_radius_limit']
        require(row['U0']==energy, 'Launch energy')
        nodes = old['fractions'](omega, data['high_native_couplings'], row['angle_radians'])
        intervals(nodes,old['STEP'],lo,hi)
        print(name, 'early and late coupling inequalities verified')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--research', type=Path, required=True)
    calculate(parser.parse_args().research)

"""Finite inequalities for the calibrated launch, with integer and rational arithmetic only."""
import argparse
from fractions import Fraction as F
import json
from math import factorial, isqrt
from pathlib import Path

SCALE = 10**40
STEP = F(1, 80000)
A0, AMIN = F("4.7"), F("4.69")
MU, CAP = F("9.388"), F(".01323")
YMIN, YMAX = F("1.83"), F("1.843")
C = F(".084")
RMAX = C/AMIN**3


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def lower_root(q):
    return F(isqrt(q*SCALE**2//1), SCALE)


def upper_root(q):
    return lower_root(q)+F(1, SCALE)


def geometry(energy, omega):
    check(F(".00831") < 4*F("3.14159")/omega < 4*F("3.1416")/omega < F(".00832"),
          "Duration")
    R = F(".999")*A0
    emission = A0**2/(4*energy)+energy/R**2
    bs = emission+lower_root(emission**2-1-R**2)-2*energy/R**2
    bsmax = bs+F(1,SCALE)
    check(A0**2-F("1.5")*energy*bsmax > MU, "Minimum mass")
    # Monotone optical integrands. The arrival slope is at most .213 up to .001006.
    tlo, thi = F(".000995"), F(".001006")
    front = lower_root(A0**2-thi**2)
    check(front > F("4.69999") and A0/(front**2-thi) < F(".213")
          and (A0-R)/A0**2 > tlo*F(".213")
          and (A0-R)/(1+R**2-A0**2/R**2) < thi/A0, "First light")
    check(F(".000045") < tlo/A0**2 < thi/front**2 < F(".000046")
          and F("1.842") < bs/(A0-tlo/A0) < bsmax/(front-thi/front) < F("1.84202"),
          "First light clocks")
    check(upper_root(1+1/(4*MU))-1 < CAP, "Density cap")
    check(CAP*(2+CAP)+A0**2/(2*MU)**2-1/(2*MU) < F(".2")**2
          and front*(1-F(".002")) > AMIN, "Speed and early radius")
    Dmax = A0**-2-2*MU/A0**4
    Dmin = AMIN**-2-2*A0**2/AMIN**4
    check(-F(".047") < Dmin < Dmax < F(".007")
          and F(".000046")+(F(".047")+6*(1+CAP)*CAP)*F(".010")+CAP < F(".02")
          and Dmax*F(".00157") < F(".000045"), "Infall envelope")
    end = F(".00832")
    rlo, rhi = F("4.59"), F("4.8")
    bmax = A0**2/(2*energy)+energy/rlo**2
    vminus = (1+rhi**2)/(F(".9")*AMIN*F(".98")+energy/rhi**2)
    check(end/F(".9") < F(".01") and bmax < F("11.4")
          and rlo < R-bmax*end < R+bmax*end < rhi and vminus < F("5.9"),
          "Donor motion")
    check(((rhi+2*energy*vminus/rlo**3)/AMIN+Dmax)/F(".98") < F("1.2")
          and (rlo/A0+Dmin)/(1+CAP) > F(".02")+6*CAP
          and F("1.842")-F("2.4")*end > F("1.8")
          and F("1.842")-F("2.4")*F(".002") > YMIN, "Clock envelope")
    # A lower approximation to the zero of the acceleration envelope
    # must not be used directly as an integral endpoint. Bound terms separately.
    ac = 2*C+lower_root(4*C**2+2*MU)
    hi = ac+F(1,SCALE)
    budget = ac**-2-A0**-2-MU*(hi**-4-A0**-4)-8*C/3*(hi**-3-A0**-3)
    check(budget < F(".000157702") < F(".0127")**2, "Arrest budget")


def fractions(omega, g, angle):
    """Enclose x at 161 times, using a contractive matrix and fixed-point Taylor sums."""
    check(0 < angle < F(".1"), "Launch angle")
    a, b = g
    rows = ((0, 0, omega, 0), (0, 0, 0, 4*omega),
            (-omega, 0, -a*a/2, -a*b/2), (0, -4*omega, -a*b/2, -b*b/2))
    matrix = [[v*STEP*SCALE for v in row] for row in rows]
    check(all(v.denominator == 1 for row in matrix for v in row), "Exact step")
    matrix = [[int(v) for v in row] for row in matrix]
    check(sum(v*v for row in matrix for v in row) < (SCALE*3//10)**2, "Norm")
    # Bound on state error, including endpoint vector and 160 steps.
    remainder = F(".3")**21/factorial(21)
    check(161*(4*remainder+F(100,SCALE)) < F("1e-25"), "Taylor allowance")
    state = []
    for parity in (0, 1):
        trig = sum((-1)**(k//2)*angle**k/factorial(k) for k in range(parity,21,2))
        state.append(trig*SCALE//1)
    state.extend([0, 0])
    nodes = [(F(1),F(1))]
    for _ in range(160):
        term = state[:]
        for k in range(1,21):
            term = [sum(a*b for a,b in zip(row,term))//(k*SCALE) for row in matrix]
            state = [a+b for a,b in zip(state,term)]
        x = F(1,2)+F(sum(v*v for v in state),2*SCALE**2)
        nodes.append((x-F("1e-20"), min(F(1), x+F("1e-20"))))
    return nodes


def certificate(nodes, early, late, exit_time, last):
    check(all(F(".5") < lo <= hi <= 1 for lo,hi in nodes), "Node range")
    amp = sum(upper_root(2*F(".979")*STEP*(left[1]-right[0])/AMIN**3)
              for left,right in zip(nodes[:52],nodes[1:53]))
    W0 = YMIN*F(".978")*(1-nodes[52][1]**2)
    W1 = YMIN*F(".978")*(1-nodes[-1][1]**2)
    check(W0/A0**3-RMAX > 2*(early*amp)**2, "Early capture")
    check(W1 > F("1.3311") and F(".000045")+W1/A0**3-F(".00007") > F(".0127"), "Infall")
    t1 = Z = F(0)
    for lo,_ in nodes[1:]:
        dt = F((STEP/(YMIN*lo))*SCALE//1+1,SCALE)
        e = min(CAP,YMAX*F(".979")*(1-lo**2)*A0**3/AMIN**6)
        t1 += dt
        Z += dt*upper_root(2*e)
    check(t1 < F(".00157") and Z < F(".000187"), "Initial motion")
    def w(z):
        q = z/F(".0012")
        return lower_root(2*(W1/A0**3-RMAX-F(".01272")*q*q*(3+2*q)))
    dz = (F(".0005")-Z)/400
    travel = t1+2*Z/w(Z)
    K = F(0)
    for k in range(1,401):
        speed = w(Z+k*dz)
        check(speed > F(".084"), "Traversal")
        K += dz*speed
        travel += F(dz/speed*SCALE//1+1,SCALE)
    tail = (F(".002")+F(".00631")/nodes[-1][1])/YMAX
    check(travel < exit_time < F(".0067") < F(".0078") < last < tail, "Timing")
    Q = YMAX*F(".979")*(nodes[-1][1]**2-F(".25"))/AMIN**3
    check(upper_root(Q)+upper_root(RMAX-K) < late*lower_root(K), "Late drainage")


def calculate(research):
    def read(path):
        return json.loads((research/path).read_bytes(),parse_float=F)
    data = read("HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json")
    rows = read("HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json")["rows"]
    omega = read("HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json")["omega_high1"]
    energy = data["retained_energy_unit"]
    check(F(".978") < energy < F(".979"), "Energy")
    geometry(energy,omega)
    bounds = {"center": ("33.80", "5.94", ".006635", ".007864"),
              "half_positive": ("33.02", "6.11", ".006632", ".007849")}
    for name,values in bounds.items():
        row, = [r for r in rows if r["case"]==name and r["grid"]=="oct_mesh"
                and r["status"]=="upper_radius_limit"]
        check(row["U0"] == energy, "Launch energy")
        nodes = fractions(omega,data["high_native_couplings"],row["angle_radians"])
        certificate(nodes,*map(F,values))
        print(name, "all table inequalities verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    calculate(parser.parse_args().research)

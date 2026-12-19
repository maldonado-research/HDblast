"""Independent finite-exposure check in wall proper time. Requires SciPy.

Use a separate unit interval for each linear segment of the control.
Differentiate the integrated mean by a complex perturbation of the value
at opening, including all changes in segment lengths. No study imports.
"""
from cmath import exp, sqrt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

E, B = 1.8, 9/8
A = (1+E**2)**.5
G = 3*A/E-E/A
SIGMA0 = (A-(A*A-8/E**2)**.5)/(2*E)
Z0 = .40539201703575862
OPEN = 3.671418026706
WIDTH = 1.


def rhs(row, alpha):
    # Sigma is the emitter density. Y is the receiver's comoving yield.
    sigma, z, Y = row[:3]
    b = A-2*E*sigma
    mass = E**2*(A*A-b*b)
    S = B+Y*z**4
    H = sqrt(S*S-1-z*z+mass*z**4)
    k = z/(S+H)
    loss = alpha*sigma*(G-8*sigma)*b*k
    dY = 2*E**3*b*loss/(S+H)
    return -loss, -H*z, dY, k, mass


def initial(step):
    # Follow the first incoming ray from first light to the emitter.
    def arrival(t, row):
        return row[3].real-1/E
    arrival.terminal = True

    def launch(t, row):
        ds,dz,dY,k,mass = rhs(row,1.)
        v = row[3]
        return ds,dz,dY,k*(1+v*v-mass*v**4)/2

    y = (complex(SIGMA0),Z0,0.,Z0)
    sol = solve_ivp(launch,(0.,OPEN),y,method="DOP853",events=arrival,
                    rtol=5e-14,atol=2e-16,max_step=step)
    assert sol.status == 1
    row = sol.y[:,-1].copy()
    row[3] = 0.  # Replace the ray coordinate by integrated flux in 1e-6 units.
    return sol.t[-1],row


def calculate(step):
    first,seed = initial(step)
    assert OPEN-first > 1 and WIDTH >= .5 and abs(first-2.2377428738681)<1e-11

    def measure(c):
        if c == 'full' or c == 'jump':
            before = 1. if c == 'full' else 0.
            segments = [(OPEN-first,before,before,False),(WIDTH,1.,1.,True)]
        else:
            segments = [(.5,1.,0.,False),(OPEN-first-(1+c)/2,0.,0.,False),
                        (c/2,0.,c,False),((1-c)/2,c,1.,True),
                        (WIDTH-(1-c)/2,1.,1.,True)]

        row = seed
        for duration,lo,hi,record in segments:
            def field(s,y):
                ds,dz,dY,_,_ = rhs(y,lo+(hi-lo)*s)
                rate = 1e6*dY*y[1]**4 if record else 0.
                return duration*ds,duration*dz,duration*dY,duration*rate
            sol = solve_ivp(field,(0.,1.),row,method="DOP853",max_step=step,
                            rtol=5e-14,atol=2e-16)
            assert sol.success
            row = sol.y[:,-1]
        _,z,Y,integral = row
        return 1e-6*integral/WIDTH,Y*z**4,Y

    def slope(c):
        return measure(c+1e-18j)[0].imag/1e-18

    slopes = [slope(j/10) for j in range(11)]
    assert all(x>y for x,y in zip(slopes,slopes[1:])) and slopes[0]>0>slopes[-1]
    root = brentq(slope,0.,1.,xtol=2e-14)
    cases = ('full','jump',0.,.5,1.,root)
    rows = [tuple(v.real for v in measure(c)) for c in cases]
    assert rows[1][0] > rows[-1][0] > max(row[0] for row in rows[2:-1])
    for c in (.5,root):
        delta = 1e-5
        fd = (measure(c+delta)[0]-measure(c-delta)[0]).real/(2*delta)
        assert abs(fd-slope(c)) < 2e-15
    return cases,rows


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    old,coarse = calculate(.125)
    cases,rows = calculate(.0625)
    assert abs(old[-1]-cases[-1]) < 1e-11
    print('control, mean flux, flux ratio, closing density ratio, closing yield ratio')
    for key,row,prev in zip(cases,rows,coarse,strict=True):
        assert max(abs(x/y-1) for x,y in zip(row,prev,strict=True)) < 1e-11
        ratios = [x/y for x,y in zip(row,rows[0],strict=True)]
        print(key,*(f'{v:.14g}' for v in (row[0],*ratios)))

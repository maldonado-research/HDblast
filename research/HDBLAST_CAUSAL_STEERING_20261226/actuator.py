"""Check the steering reserve, dissipation and work in actuator.md."""
from fractions import Fraction as Q
from math import cos, sin, pi, exp, fsum


def bounds():
    # Use the source inequalities in source.md. No transport data enter.
    k, delta, R = Q(2, 5), Q('.005'), Q('5e-6')
    assert k * delta**2 / 2 <= R
    assert 1 + Q('1.8')**2 < Q('2.06')**2
    j = Q('.13')
    for x in (Q('.064'), Q('.203')):
        assert x * (Q('2.55') - 8*x) > j
    # J0 is concave in Sigma. f = 1.01 J0/[800*(Sigma/ref)^(5/2)].
    assert 800**2 * (Q('.203') / Q('.10278215'))**5 < 4400**2
    f = Q('1.01') * j / 4400
    v = Q('5.4e-6')
    assert (Q('.3')*j/Q('2.06') * Q('.3'))**3 * f**2 > v**3
    assert v > R
    # Maximum |m'| on the faster ramp, using pi < 22/7.
    rate = Q('.165')
    assert (delta * Q(22, 7) / Q('.124'))**2 * Q(27, 16) < rate**2
    assert k * delta * rate / j < Q('.00254')
    assert Q('.036') + Q('.00254') < Q('.236')
    print('Reserve fits. Additional dissipation below 0.00254 J.')


def check_work(tau, count):
    # Divide a and m by delta and energies by k*delta^2.
    # Each row gives interval length and coefficients of 1,cos(t),cos(2t)
    # at phase t=pi*local_time/length.
    segments = [(.080, .375, -.5, .125), (.035, 1., 0., 0.),
                (.062, .375, .5, .125)]
    a = drive = drag = 0.
    for length, c0, c1, c2 in segments:
        b = pi*tau/length
        u1 = c1/(1+b*b)
        u2 = c2/(1+4*b*b)
        transient = a - (c0 + u1 + u2)
        step = length/count
        powers, heats = [], []
        for i in range(count+1):
            t = pi*i/count
            m = c0 + c1*cos(t) + c2*cos(2*t)
            a = (c0 + u1*(cos(t)+b*sin(t)) + u2*(cos(2*t)+2*b*sin(2*t))
                 + transient*exp(-step*i/tau))
            velocity = (m-a)/tau
            weight = 1 if i in (0,count) else (4 if i % 2 else 2)
            powers.append(weight*m*velocity)
            heats.append(weight*tau*velocity**2)
        drive += step*fsum(powers)/3
        drag += step*fsum(heats)/3
    # Energy at shutoff remains in the coordinate, then heats the layer.
    tail = a**2/2
    assert abs(drive - drag - tail) < 2e-10
    bound = min(1., tau*5*pi*pi/16*(1/.16+1/.124),
                (.035 + 35*(.16+.124)/256)/tau)
    assert 0 < drive < bound and drag > 0 and tail >= 0
    return drive, tail


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    bounds()
    print('tau, work/(k delta^2), E(.697)/(k delta^2), work at k=.4 delta=.004')
    for tau in (.001, .005, .01, .02, .04, .08, .16, .32, 1.):
        work, tail = check_work(tau, 4096)
        finer, _ = check_work(tau, 8192)
        assert abs(work-finer) < 2e-10
        print(tau, f'{finer:.10f}', f'{tail:.10f}', f'{.4*.004**2*finer:.9g}')

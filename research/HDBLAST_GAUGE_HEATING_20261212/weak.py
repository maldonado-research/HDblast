"""Rational inequalities for the weak thermal friction exclusion in weak.md.

Call verify([tail0, tail1]) with the exact serialized cold cuts, in mixture order.
Run without arguments to verify the inequalities on the indicated input boxes.
"""
from fractions import Fraction as F


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def verify(tails=None):
    height, crest, gate = map(F, ('.01272', '.0012', '.00123'))
    radius, mass, start, h, speed = map(F, ('4.70','9.42','.0135','.025','.163'))
    z, S, K, w0 = map(F, ('1.084','.0067','10','.054'))
    boxes = [('.0010512','.04000'), ('.0010535','.03885')]
    if tails is not None:
        require(len(tails) == 2, 'two cold cuts')
        for row, (pmin, umin) in zip(tails, boxes):
            a, H, mu, p, v = [F(str(row[k])) for k in ('a','H','mu','phi','u')]
            require(row['r'] == row['x'] == 0 and 0 < a <= radius and H <= -start and
                    mu >= mass and F(pmin) <= p < crest and F(umin) <= v <= F('.04001'),
                    'cold cut values')
            q = p/crest
            e = height*q**2*(3-2*q) + v**2/2
            require(a**4*(H**2+1/a**2-e*(2+e)) >= mass, 'projected mass')
            require(e*(2+e)+mu/a**4-1/a**2 >= start**2, 'projected negative H')
    require(radius**2 < 4*mass and radius**2 < z*z*2*mass, 'geometric bounds')
    require(F('.0132')*(2+F('.0132')) > 1/(4*mass) and
            speed**2 > 2*F('.0132'), 'density and velocity')
    require(mass*(1/(2*mass)-1/radius**2)**2 < h**2 and
            1/radius**2-2*mass/radius**4 < S, 'H and H derivative')
    require(F('.005')*F('.04001')**2 < w0**4, 'initial seed')
    for x, cap in [(1051, F('.011')), (1230, F('.0052'))]:
        require(95**10 < cap**5 * (x*x+F('.01')) * (1+F(x,69)**2)**10,
                'fifth power of port drag')
    require(F('3.19') > F('.163')*12+gate and
            (F('3.19')-crest-F('.000015'))**2 * F('.0025') < 2*height,
            'post-shoulder force')
    v0, v1, v2 = map(F, ('.0205','.048','.065'))
    t0, t1, t2, t3 = map(F, ('.01','4.1','7.5','12'))

    def gamma(I):
        return K * (z*(w0 + K*I/4))**3

    def integral(t):
        return (S*t+h-start)/3

    require(gamma(t0*speed**2) < F('.0021'), 'first damping bound')
    for pmin, umin in boxes:
        q = F(pmin)/crest
        initial = height*q*q*(3-2*q)+F('.99')*F(umin)**2/2
        path = gate-F(pmin)
        loss = (F('.011')+F('.0021'))*speed*path
        require(path < v0*t0 and initial-loss > height+v0*v0/2, 'first climb')
    stages = [
        (t1, v1, t0*speed**2+t1*v1**2, F('.0062'), F('.0068')),
        (t2, v2, integral(t2), F('.015'), F('.005')),
        (t3, speed, integral(t3), F('.029'), F('0'))]
    for t, travel, I, G, lower in stages:
        force = F('.0025')*(F('3.19')-gate-travel*t)
        drag = (F('.0052')+G)*min(travel,v2)
        require(gamma(I) < G and force-drag > lower, 'speed comparison')
    require(t0+(v1-v0)/F('.0068') < t1 and t1+(v2-v1)/F('.005') <= t2,
            'speed deadlines')
    vcrit = F('.0473')
    gain = S*t0+(2*S*vcrit/3-S*v0+v0**3)/F('.0068')
    require(3*v0**2 < S < 3*vcrit**2 and vcrit < v1 and
            gain < F('.0123') < start, 'maximum H gain')
    require((3*v2**2-S)*(t3-t2)>h, 'final contradiction')


if __name__ == '__main__':
    verify()
    print('Verified weak-heating inequalities on the stated input boxes.')

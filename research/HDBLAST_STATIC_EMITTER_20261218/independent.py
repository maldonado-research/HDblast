"""Fixed-radius emitter and absorbing wall, integrated in N=log(a/2).

Run python3 -I -B independent.py. Standard library only. Energies are per
unit solid angle in wall units, with both emitting faces included.
Each arriving increment dY enters the hidden state at its own conformal time.
"""
from math import exp, log, sqrt

E = 9/5
A = sqrt(1+E*E)
B = 9/8
D0 = sqrt(A*A-8/(E*E))


def require(test, why):
    if not test:
        raise ArithmeticError(why)


def integrate(steps):
    # mu, Y=a^4 R, retarded time, mass cost beyond 2BY, wall heat,
    # wall pressure work, local energy from both static emitters.
    # Then eta, hidden-minus-visible b, coherence v, forward and inverse
    # transfers (both nonnegative), and the signed mixing contribution.
    state = (8.,) + (0.,)*12
    max_dec_error = 0.

    def rhs(N, state):
        nonlocal max_dec_error
        mu, Y = state[:2]
        b, v = state[8:10]
        a = 2*exp(N)
        D = sqrt(A*A-mu/E**2)
        R = Y/a**4
        H = sqrt((B+R)**2-1-1/a**2+mu/a**4)
        barrier = 4*D - 2*A + 1/A
        require(0 < mu <= 8 and Y >= 0 and H > 0 and 0 < D < A and
                barrier > 0 and a > E, 'outside the expanding emitting branch')
        K = 2*D*D*barrier/(E*(A+D))
        power = K*mu                        # -dmu/du
        # Static-shell density and pressure in common units kappa_5^2 * E.
        # The last term in the curvature jump is the outgoing Vaidya term.
        jump = (E**2+mu/E**2)/D - E**2/A + power/(2*E*D**3)
        density, pressure = 3*(A-D), jump-2*(A-D)
        max_dec_error = max(max_dec_error, abs(pressure-density))
        require(density > 0 and abs(pressure) <= density+2e-14,
                'surface dominant energy condition')
        # Normal stress balance on the one-sided emitting interface.
        time_average = E/A + jump/(2*E)
        angle_average = (A+D)/(2*E)
        recoil = (-density*time_average + 3*pressure*angle_average)/(6*E)
        require(abs(recoil-power/(4*E**3*D**2)) < 3e-14, 'normal force')
        W = B+H+R
        du = 1/(a*W*H)
        spent = power*du
        dY = spent/(2*W)
        deta = 1/(a*H)
        db = dY + (4*v-2*b)*deta
        dv = (-4*b-2*v)*deta
        hidden, visible = (Y+b)/2, (Y-b)/2
        return (-spent, dY, du, 2*(H+R)*dY, dY/a, Y/a, spent/(2*D),
                deta, db, dv, hidden*deta, visible*deta, -2*v*deta)

    def shift(x, k, factor):
        return tuple(y+factor*z for y,z in zip(x,k))

    dN = log(3)/steps
    for i in range(steps):
        N = i*dN
        k1 = rhs(N,state)
        k2 = rhs(N+dN/2,shift(state,k1,dN/2))
        k3 = rhs(N+dN/2,shift(state,k2,dN/2))
        k4 = rhs(N+dN,shift(state,k3,dN))
        increment = tuple((j+2*k+2*l+m)/6 for j,k,l,m in zip(k1,k2,k3,k4))
        state = shift(state,increment,dN)
        Y, b, v = state[1], state[8], state[9]
        require(b*b+v*v <= Y*Y+2e-14, 'population and coherence bound')
    rhs(log(3),state)
    mu,Y,u,cost,heat,work,emitted,eta,b,v,forward,inverse,mixing = state
    require(forward > 0 and inverse > 0 and 0 < (Y-b)/2 < Y,
            'visible and hidden populations')
    D = sqrt(A*A-mu/E**2)
    residuals = (abs(8-mu-2*B*Y-cost), abs(heat-work-Y/6),
                 abs(emitted-E**2*(D-D0)),
                 abs((Y-b)/2-(forward-inverse+mixing)))
    return state, max_dec_error, residuals


def main():
    print('steps    mu                 Y                  u                 '
          'eta                visible Y          max change  max balance error')
    last = previous_change = None
    for steps in (32,64,128,256,512,1024):
        vals, dec, errors = integrate(steps)
        change = max(abs(x-y) for x,y in zip(vals,last)) if last else None
        if previous_change and steps <= 512:
            require(13 < previous_change/change < 19, 'fourth-order refinement')
        delta = f'{change:.3e}' if change else '    --   '
        columns = (*vals[:3], vals[7], (vals[1]-vals[8])/2)
        print(f'{steps:5d}', *(f'{v:.15f}' for v in columns), delta,
              f'{max(errors):.3e}')
        last,previous_change = vals,change
    mu,Y,u,cost,heat,work,emitted,eta,b,v,forward,inverse,mixing = vals
    visible = (Y-b)/2
    R = Y/6**4
    H = sqrt((B+R)**2-1/36-1+mu/6**4)
    require(change < 2e-11 and max(errors) < 1e-12 and dec < 2e-14,
            'final refinement, balance or pressure')
    for label,value in zip(('mu','Y','u','R','H','mass cost beyond 2BY',
                            'wall heat','wall pressure work','wall radiation Y/6',
                            'local emission','conformal time eta','b','v',
                            'forward','inverse','signed mixing','visible Y',
                            'visible R','visible fraction'),
                           (mu,Y,u,R,H,cost,heat,work,Y/6,emitted,eta,b,v,
                            forward,inverse,mixing,visible,visible/6**4,visible/Y)):
        print(f'{label:24s} {value:.15f}')
    print('Maximum sampled pressure-density discrepancy',f'{dec:.3e}')
    print('Mass, wall, emitter, visible balance errors',*(f'{v:.3e}' for v in errors))


if __name__ == '__main__':
    main()

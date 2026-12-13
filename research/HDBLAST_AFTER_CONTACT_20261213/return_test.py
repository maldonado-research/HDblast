"""Check the transverse phase coefficient for a rotating impulse and an unequal endpoint."""
import numpy as np
from scipy.integrate import solve_ivp

I = np.eye(4, dtype=complex)
sigma_x = np.array([[0, 1], [1, 0]])
sigma_y = np.array([[0, -1j], [1j, 0]])
sigma_z = np.diag([1, -1])
gamma = np.array([np.kron(sigma_x, u) for u in (sigma_x, sigma_y, sigma_z)]
                 + [np.kron(sigma_z, np.eye(2))])
mass = .28611890789888017
duration = 2*np.pi


def solve(k, axis, tol, field=1., slope=0.):
    p = k*np.eye(3)[axis]

    def h(t):
        impulse = field*np.array([.1*np.sin(t), .2*(1-np.cos(t)), .3*np.sin(2*t)])
        return ((p+impulse) @ gamma[:3].reshape(3, -1)).reshape(4, 4) + (mass+slope*t)*gamma[3]

    def rhs(t, data):
        return (-1j*h(t) @ data.reshape(4, 4)).ravel()

    run = solve_ivp(rhs, (0., duration), I.ravel(), t_eval=[duration],
                    rtol=tol, atol=.001*tol, method='DOP853')
    assert run.success
    U = run.y[:, -1].reshape(4, 4)
    assert np.linalg.norm(U.conj().T @ U - I) < 2e-7
    w = np.hypot(k, mass)
    P = (I+h(0)/w)/2
    Q = (I+h(duration)/np.hypot(k, mass+slope*duration))/2
    f = np.linalg.norm(Q @ U @ (I-P))**2
    # d is the positive compression here. This diagnostic does not assume commutation.
    d = np.linalg.det(I-P+U @ P)
    longitudinal = field*duration*[0, .2, 0][axis]
    corrected = d*np.exp(2j*(w*duration+longitudinal))
    return f, -k*np.angle(corrected)


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    for a in range(3):
        assert solve(.4, a, 2e-11, field=0.)[0] < 1e-24
        assert solve(.4, a, 2e-11, field=0., slope=-.01)[0] > 1e-7
        assert solve(.4, a, 2e-11)[0] > 1e-4
        # Time means of the three squared impulse components.
        squares = [.005, .06, .045]
        target = duration*(sum(squares)-squares[a])
        vals = [solve(k, a, 2e-11)[1] for k in (8., 16., 32., 64., 128.)]
        refined = solve(128., a, 2e-12)[1]
        assert abs(refined-vals[-1]) < 2e-6
        errors = abs(np.array(vals)-target)
        assert errors[-1] < .005*target and errors[-1] < .2*errors[0]
        print('axis, transverse integral, phase estimates', a, round(float(target), 6),
              [round(float(v), 6) for v in vals])


if __name__ == '__main__':
    main()

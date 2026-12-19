"""What is identifiable in two ideal emitter histories? NumPy only."""
from pathlib import Path
import runpy
from types import SimpleNamespace
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

m = SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name('echo.py'))))
e, c, a, d = m.e, m.c, m.a, m.d


def infer(power, electric, ell=2, rate=1., end=m.END):
    """Reconstruct late local forcing and the wall shear difference.

    Inputs are differences from a common reference at the late Lobatto
    nodes. Only values of the supplied histories are used, no derivatives.
    """
    n = len(power)
    _, post, strip, s, *_ = m.meshes(n, end)
    t, Q, Dt, radial, outer, inner = post
    L = ell*(ell+2)
    lam, D = L/e**2, (L-3)/e**2
    sig, j, b, bt, mu = m.bg(t)

    def core(z, output=False):
        C = z[:, 7:]
        q, theta, kap, bk, nu, psi, Z = z[:, :7].T[:, :, None]
        K = Z-e**2*m.diag(C)
        F = power[:, None]/sig-(j-8*sig)*(q-j*(Q@q)/2)
        if output:
            # Separate the passive marker response from extra drive.
            y = np.linalg.solve(np.eye(n)+rate*Q, rate*(Q@nu)/4)
            return F-y, (Z+K)/e**2, (theta+kap)/3+(b/(2*e)-2*sig)*q, psi, q/2-bk, Z
        derivatives = np.hstack((
            -2*theta+(8*sig+j/2)*q-F, lam*q/2+(5*c+a)*kap-3*c*F-2*D*psi,
            -lam*bk-d*theta, F-5*kap/3-2*D*K/3-d*q/2,
            -theta, (theta+lam*Z)/3, -2*electric[:, None]-q/2-psi))
        cp = m.transport(inner, radial, L, C, (theta-kap)/3-c*q/2,
                         psi, q/2+bk, Z/e**2-m.diag(C)/2)
        return np.hstack((Q@derivatives, Q@cp))

    recovered = m.iterate(core, np.zeros((n, n+7)), 2e-18)
    extra, face, ax, psi, i0, Z = core(recovered, True)

    def late(G):
        gp = m.transport(outer, radial, L, G, ax, psi, i0, Z/e**2-face/2)
        y = Q@gp
        return face.T+y-m.diag(y).T

    incoming = m.iterate(late, np.zeros((n, n)), 2e-18)[0]
    _, qpre, _ = m.nodes(n, m.RET)

    def early(G):
        gp = m.transport(strip, lambda f:f@Q.T, L, G)
        y = qpre@gp
        return incoming+y-y[-1, :]

    before = m.iterate(early, np.zeros((n, n)), 2e-18)
    boundary = np.sum(m.evaluate(n)(s/m.RET)*before.T, axis=1)
    return extra.ravel(), boundary


def check(ell=2, rate=1., gamma=None, n=29):
    change = m.solve(n, ell, rate, gamma)[0]
    post = m.meshes(n, m.END)[1]
    power = change['power']
    # No early receiver input. Allow a freely chosen late local drive.
    zero = np.zeros(n)
    fake = m.surface(post, ell, rate, zero, target=power)[0]
    extra, boundary = infer(power, fake['electric'], ell, rate)
    replay = m.surface(post, ell, rate, zero, extra=extra)[0]
    t = change['u']-m.RET
    # Add a smooth, unrelated local signal to the true wall response.
    probe = 0.06*t**2*np.cos(7*t)
    mixed = m.surface(post, ell, rate, change['incoming'], extra=probe)[0]
    errors = []
    for profile, truth, expected in (
            (change, zero, change['boundary']), (fake, extra, zero),
            (replay, extra, zero), (mixed, probe, change['boundary'])):
        x, y = infer(profile['power'], profile['electric'], ell, rate)
        errors.append(max(max(abs(x-truth)), max(abs(y-expected))))
        for key in ('gap_error', 'core_error', 'electric_error'):
            assert max(abs(profile[key])) < 3e-10, key
    err = max(errors)
    match = max(abs(replay['power']-power))
    assert err < 2e-12 and match < 2e-18, (err, match)
    assert max(abs(fake['electric'])) < .001*max(abs(change['electric']))
    print('ell %d rate %g gas %s | final tide %.10g | mimic %.10g | drive %.10g | power error %.2g | inverse error %.2g'
          % (ell, rate, gamma, change['electric'][-1], fake['electric'][-1], extra[-1], match, err))


if __name__ == '__main__':
    for degree in (2, 4):
        for speed in (.25, 1., 4.):
            check(degree, speed)
    for gas in (0., 3., 100.):
        check(gamma=gas)

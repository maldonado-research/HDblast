"""Check the two entropy limits directly in emitter proper time. Requires SciPy."""
from math import sqrt
from pathlib import Path
import runpy

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

model = runpy.run_path(str(Path(__file__).with_name("independent.py")))
A, B, e = (model[k] for k in ("A", "B", "E"))
OPEN, CLOSE = model["START"], model["END"]
TARGET = 1.0568242627433


def check(step):
    start, row = model["launch"](step)
    z0, _, b0, u0, density0, yield0, heat0, work0, _ = row
    entropy0 = 2*density0  # normalize T at the common cut to 1
    _, ref, _ = model["track"](start, OPEN, row, "full", 0., step)
    ref[8] = 0.
    _, ref, _ = model["track"](OPEN, CLOSE, ref, "full", 0., step)

    def experiment(bound, fixed_sigma):
        # State in proper time u: wall age, inverse radius, source density,
        # thermal entropy, comoving yield, heat, work and incident exposure.
        seed = [start, z0, (A-b0)/(2*e), entropy0, yield0, heat0, work0, 0.]

        def rates(v, preparing):
            _, z, density, entropy, Y, _, _, _ = v
            b = A - 2*e*density
            mass = e*e*(A*A-b*b)
            H = sqrt((B+z**4*Y)**2 - 1 - z*z + mass*z**4)
            x = B+z**4*Y+H
            dt = x/(b*z)
            temperature = entropy/entropy0
            pressure = temperature*entropy-density
            floor, cap = model["limits"](b)
            current = (3*b/e)*((pressure if preparing else cap)-floor)
            sigma = bound if fixed_sigma else bound/temperature
            ds = -current*(sigma if preparing else 1/temperature)
            dY = 2*e**3*b*current/x
            return (dt, -H*z*dt, -current, ds, dY, z*dY,
                    H*z*Y*dt, 0. if preparing else z**4*dY)

        def segment(u, state, stop, preparing):
            def event(_, v):
                return v[0]-stop

            event.terminal = True
            sol = solve_ivp(lambda _, v: rates(v, preparing), (u, u+.25), state,
                            events=event, method="DOP853", max_step=step/8,
                            rtol=5e-14, atol=1e-16)
            assert sol.success and sol.status == 1
            for _, z, density, entropy, Y, heat, work, _ in sol.y.T:
                temperature = entropy/entropy0
                vacuum = density-temperature*entropy/2
                loss = density0-density
                predicted = (bound-1)*loss
                if fixed_sigma:
                    predicted -= bound**2*loss**2/(4*density0)
                assert abs(vacuum-(predicted if preparing else 0.)) < 2e-13
                assert temperature > 0 and vacuum > -2e-13
                assert abs(z*Y-heat+work) < 2e-12
                lo, hi = model["limits"](A-2*e*density)
                assert lo < density-2*vacuum <= hi+2e-13
                if fixed_sigma and not preparing:
                    assert bound*temperature >= 1
            return sol.t[-1], sol.y[:, -1].copy()

        u, first = segment(u0, seed, OPEN, True)
        density, entropy = first[2:4]
        lo, hi = model["limits"](A-2*e*density)
        fraction = (entropy**2/entropy0-density-lo)/(hi-lo)
        # Convert remaining vacuum energy to heat at fixed density in the
        # instantaneous restart limit. The thermal entropy can only increase.
        first[3] = sqrt(2*density*entropy0)
        assert first[3] >= entropy-2e-13
        _, final = segment(u, first, CLOSE, False)
        return (1e6*final[7]/ref[8], fraction, entropy/entropy0,
                final[1]**4*final[4]/(ref[0]**4*ref[5]), final[4]/ref[5])

    print("cap, mean flux ratio, fraction before opening, T/T* before opening,"
          " closing density and yield ratios")
    results = []
    for fixed, low, high in ((False, 4.1, 4.2), (True, 4.5, 4.54)):
        def excess(value):
            return experiment(value, fixed)[0]-TARGET

        root = brentq(excess, low, high, xtol=1e-13)
        print("T* sigma" if fixed else "T sigma")
        assert excess(low) < 0 < excess(high)
        for bound in ((low, root, high) if fixed else (1.25, 2., low, root, high)):
            values = experiment(bound, fixed)
            print(*(f"{v:.13g}" for v in (bound, *values)))
            results.extend([bound, *values])
            if bound == 2.:
                assert abs(values[0]-1.03291588503) < 1e-10
            if bound == root:
                ratio, frac, temp, density, comoving = values
                assert abs(ratio-TARGET) < 2e-13
                assert 0 < frac < 1 and 0 < temp < 1
                assert 0 < density < 1 and 0 < comoving < 1
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    coarse, fine = check(.0625), check(.03125)
    drift = max(abs(x-y) for x,y in zip(coarse, fine, strict=True))
    print("largest absolute step change", drift)
    assert drift < 1e-10

"""Deterministic stress test of signed radial impulses on an expanding 5D shell.

Run python3 -I -B audit.py. No input files, external packages, or random choices.
Decimal arithmetic checks the finite grid. The all-history proof is in audit.md.
"""
from decimal import Decimal as D, localcontext


C = D(9) / 8                     # tension plus fixed potential
FIRST, LAST, MU0 = D(2), D(6), D(8)
ZERO, ONE = D(0), D(1)
EPS = D('1e-35')
GRID = tuple(map(D, (2, 3, 4, 5, 6)))
NET = (D(-1), D('-.5'), ZERO, D('.25'), D('.5'), ONE)


def check(predicate, message):
    if not predicate:
        raise ArithmeticError(message)


def rate(a, radiation, mass):
    return ((C + radiation)**2 - 1 - 1/a**2 + mass/a**4).sqrt()


def mass_from_rate(a, radiation, H):
    return a**4 * (H*H + 1 + 1/a**2 - (C + radiation)**2)


def absorb_limit(a, R, mu, H):
    # Largest pure incident change in R that keeps mu nonnegative.
    return mu / (2*a**4*(C + R + H))


def options(a, R, mu, H):
    """Use the net jump z and the extra normal impulse to vary I and O."""
    cap = absorb_limit(a, R, mu, H)
    for q in NET:
        if (q < 0 and not R) or (q > 0 and not mu):
            continue
        z = q * (R if q < 0 else cap)
        minimum = abs(z)
        maximum = H - rate(a, R+z, ZERO)
        check(maximum >= minimum-EPS, 'empty pressure interval')
        # The upper endpoint is used for full reflection of the available
        # mass budget. The pure incident endpoint already exhausts it at q=1.
        fractions = (0,) if q == 1 or (not q and not mu) else (
            (0, 1, 2) if not q else (0, 1))
        for j in fractions:
            pressure = minimum + j*(maximum-minimum)/2
            incoming, outgoing = (pressure+z)/4, (pressure-z)/4
            check(incoming >= 0 and outgoing >= 0, 'negative fluence')
            empty_mass = q == 1 or j == 2 or (not q and not mu)
            empty_radiation = q == -1 or (not q and not R)
            yield incoming, outgoing, empty_mass, empty_radiation


class Survey:
    def __init__(self):
        self.b = max(FIRST, min(LAST, (2*MU0).sqrt()))
        self.m = rate(self.b, ZERO, MU0)
        self.price = 2*(C + self.m)
        self.limit = MU0 / (self.price*LAST**4)
        self.visits = 0
        self.saturating = 0
        self.peaks = {key: [0, ZERO] for key in (
            'all', 'multiple', 'net loss at a pulse', 'pure emission',
            'reflection', 'mixed nonzero net', 'two sign reversals')}
        self.max_mass_error = ZERO
        self.max_ledger_excess = ZERO
        self.best = None

    def record(self, X, history):
        final = X/LAST**4
        check(final <= self.limit + EPS, 'radiation exceeds envelope')
        if abs(final-self.limit) < EPS:
            self.saturating += 1
        net = [1 if i > o else -1 for _,i,o in history if i != o]
        changes = sum(x != y for x,y in zip(net,net[1:]))
        flags = (True, len(history) >= 2, -1 in net,
                 any(i == 0 for _,i,o in history),
                 any(i == o for _,i,o in history),
                 any(i and o and i != o for _,i,o in history),
                 changes >= 2)
        if final > self.peaks['all'][1]:
            self.best = history
        for values, flag in zip(self.peaks.values(), flags):
            if flag:
                values[0] += 1
                values[1] = max(values[1], final)

    def explore(self, index, X, mu, history=()):
        if index == len(GRID):
            self.record(X, history)
            return
        a = GRID[index]
        volume = a**4
        R = X/volume
        H = rate(a, R, mu)
        for I,O,empty,zero_R in options(a, R, mu, H):
            self.visits += 1
            z, p = 2*(I-O), 2*(I+O)
            Rp, Hp = R+z, H-p
            check(Hp > 0 and Rp >= -EPS, 'inadmissible wall')
            # Advance by the Friedmann constraint, independently of the
            # ledger and the linear pure-absorption capacity formula.
            mup = mass_from_rate(a, Rp, Hp)
            slope, bend = H*p+(C+R)*z, p*p-z*z
            residual = abs(mup - (mu + volume*(bend-2*slope)))
            self.max_mass_error = max(self.max_mass_error, residual)
            check(residual < EPS and mup >= -EPS, 'mass mismatch')
            if empty:
                check(abs(mup) < EPS, 'mass boundary missed')
                mup = ZERO
            # Additional check on the affine path through an impulse.
            if 0 < slope < bend:
                check(mu - volume*slope*slope/bend >= -EPS,
                      'mass dips below zero during a pulse')
            Xp = X + volume*z
            if zero_R:
                check(abs(Xp) < EPS, 'radiation boundary missed')
                Xp = ZERO
            check(Xp >= 0, 'negative radiation')
            excess = mup + self.price*Xp - MU0
            self.max_ledger_excess = max(self.max_ledger_excess, excess)
            check(excess <= EPS, 'prefix exceeds envelope')
            if I or O:
                trace = history + ((a,I,O),)
            else:
                trace = history
            self.explore(index+1, Xp, mup, trace)

    def single(self):
        # Locate the maximizer without using the predicted b in the scan.
        trial = []
        for j in range(513):
            a = FIRST + (LAST-FIRST)*j/512
            H = rate(a, ZERO, MU0)
            z = absorb_limit(a, ZERO, MU0, H)
            check(H > z and abs(mass_from_rate(a, z, H-z)) < EPS,
                  'single-pulse endpoint')
            trial.append((a**4*z/LAST**4, a))
        optimum, radius = max(trial)
        check(radius == self.b and abs(optimum-self.limit) < EPS,
              'single-pulse optimum')
        check(sum(abs(value-optimum) < EPS for value,_ in trial) == 1,
              'grid tie')
        print(f'513 single pulses, best radius {radius}, R_f {optimum:.15f}')

    def control(self):
        # Deliberately remove the normal impulse. This breaks p >= |z|.
        a = self.b
        z = (C*C + MU0/a**4).sqrt() - C
        H = rate(a, ZERO, MU0)
        check(abs(mass_from_rate(a,z,H)) < EPS, 'control mass')
        final = a**4*z/LAST**4
        check(final > self.limit, 'control failed to break the envelope')
        print(f'Zero normal impulse control, R_f {final:.15f}, ratio {final/self.limit:.9f}')

    def run(self):
        print(f'Predicted R_f ceiling {self.limit:.15f}')
        self.single()
        self.explore(0, ZERO, MU0)
        check(self.saturating == 1 and len(self.best)==1 and
              self.best[0][0]==self.b and self.best[0][2]==0,
              'unexpected maximizer')
        check(abs(self.peaks['all'][1]-self.limit) < EPS,
              'tree failed to reach ceiling')
        print(f'{self.visits} transitions, {self.saturating} saturating history')
        for label, (number, peak) in self.peaks.items():
            check(number > 0, 'missing test case')
            print(f'{label:23s} {number:7d}   max R_f {peak:.15f}')
        print(f'Largest mass residual {self.max_mass_error:.3E}')
        print(f'Largest positive ledger excess {self.max_ledger_excess:.3E}')
        self.control()


if __name__ == '__main__':
    with localcontext() as context:
        context.prec = 44
        Survey().run()

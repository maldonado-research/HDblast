# Why the same two launch angles clear the crest with the drive held fixed

For both [comparison launches](scan/results.json), the fixed drive leaves the shell field enough energy to climb the remaining slope **even after paying an upper bound on friction**. This complements the [lower bound on the cost of climbing with feedback](rays/edge.md). After illumination ends the two models obey the same local shell equations. The difference in their states at the end of illumination already determines opposite first climbs.

The control keeps the incident waveform prescribed while still allowing radiation to escape. It is a comparison calculation. It does not describe a second self-consistent source with the same returning flux.

## Inputs from the last direct ray

Let $X=V(\phi)+u^2/2$, $e=X+r$, $A=.01272$, $d=.0012$, $q=d-\phi$ and $D=1+3H+b^2$. The subscript 0 denotes the end of the pulse. The table uses stride 1 in the [control solver](scan/check.py).

| Mixture $f$ | $a_0$ | $H_0$ | $\phi_0$ | $X_0-A$ | $e_0$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| −1.134765625 | 4.69950214 | −.01354151 | .00092094417 | .00001036980 | .01284127 |
| 1.8154296875 | 4.69950489 | −.01353589 | .00092072691 | .00001443490 | .01284427 |

Both strides 1 and 2 satisfy

$$
4.699<a_0<4.70,\quad -.014<H_0<-.013,\quad .000920<\phi_0<d,\quad
u_0>0,\quad r_0\ge0,\quad e_0<.0131,\quad 10^{-5}<X_0-A<1.5\times10^{-5}.
$$

These inputs are numerical. The implications below hold for every such state satisfying the shell constraint and continuing regularly over the comparison interval.

## A sufficient condition for crossing

The [short interval estimate](rays/edge.md) applies up to a stop, crest or elapsed time .04, whichever comes first. Its proof still works at the lower displacement .000920 since $b^2(.000920)<.019$ and $b^2$ decreases thereafter. Thus $-.018\le H\le-.012$ and $.946\le D<1$.

On ascent, $\dot X=-D u^2$ and $dX/d\phi=-Du$. Write $Q=.000280$. For $0\le q\le q_0<Q$, the cubic satisfies

$$
200^2 q^2\le 2(A-V)=2A(q/d)^2(3-2q/d)\le53000q^2.
$$

The field cannot gain scalar energy during the climb. Thus $u^2=2(X-V)\le 3\times10^{-5}+53000q^2$ and

$$
X_0-X\le\int_0^Q\sqrt{3\times10^{-5}+53000z^2}\,dz <9.27\times10^{-6}.
$$

Consequently $X-A>7.3\times10^{-7}$ throughout, so $u$ cannot vanish and $-\dot q=u>\sqrt{1.46\times10^{-6}+200^2q^2}$. Even the full distance $Q$ takes less than

$$
\frac{1}{200}\operatorname{arsinh}\left(\frac{200Q}{\sqrt{1.46\times10^{-6}}}\right)<.023.
$$

This lies within the comparison interval. Both controls cross with $u^2/2>7.3\times10^{-7}$. This argument ends at the crest. The subsequent expansion is a numerical result.

## Reproduce the premises and bounds

Run the following Python block from the study root. The trapezoidal sum bounds the integral from above because the integrand is convex. The square roots are rounded upward. Four positive terms of the series for $\sinh(4.6)$ suffice for the time bound.

```python
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import runpy

scan = Path("scan/check.py").resolve()
experiment = runpy.run_path(str(scan))["Experiment"]
sim = experiment(scan.parents[2])
for f in (-1.134765625, 1.8154296875):
    for stride in (2, 1):
        a, H, phi, u, r, *_ = sim.fixed(sim.source(f), stride)
        X = sim.p.potential(phi)[0] + u*u/2
        print(f, stride, a, H, phi, X-.01272, X+r)
        assert 4.699 < a < 4.70 and -.014 < H < -.013 and .000920 < phi < .0012
        assert u > 0 and r >= 0 and X+r < .0131 and 1e-5 < X-.01272 < 1.5e-5

Q = F(".000280")
def upper(i):
    z = F(".00003") + 53000*(i*Q/16)**2
    return F(isqrt(z.numerator*10**20//z.denominator)+1, 10**10)

cost = Q/32 * (upper(0)+2*sum(upper(i) for i in range(1,16))+upper(16))
assert cost < F("9.27e-6")
s = sum(F("4.6")**k/factorial(k) for k in (1,3,5,7))
assert s*s*F("1.46e-6") > (200*Q)**2
```

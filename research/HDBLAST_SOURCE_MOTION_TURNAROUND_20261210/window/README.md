# Can the shell bounce and later expand with radiation?

The first calculation concerns an instantaneous radial flash with a moving massive source. It gives an exact turning test and a sharp limit on the initial share of conserved radiation. The second calculation starts from each of the two *finite-pulse* endpoints. It tests whether a freely decaying surface reservoir can produce a period of radiation-dominated expansion. Densities, radii and clocks use the dimensionless units of the parent study. [Finite compact pulse](../moving/README.md) · [Calibrated source waveform](../calibrated/README.md)

## Instantaneous flash

Use an initially empty, tuned, closed receiver at rest at radius $a_0$, so the gap mass is $\mu_0=a_0^2$. A dust emitter with a vacuum AdS interior starts at radius $R_0$ with radial proper velocity $v_0=dR/ds$. The positive normal roots give $\beta_i=\sqrt{1+R_0^2+v_0^2}$, $\beta_g=\sqrt{1+R_0^2-\mu_0/R_0^2+v_0^2}$ and $E_0=\mu_0/[2(\beta_i+\beta_g)]$. Let $x$ be the *remaining* fraction of proper source energy after the flash. At fixed source radius its inner-frame rapidity shifts by $\ln x$. With $B_{s0}=\beta_g+v_0$, integrating the source mass law gives

$$
\mu=\mu_0-2E_0 B_{s0}(1-x^2).
$$

The receiver is freely contracting when the front reaches radius $a$ at rate $H_-$. Its expansion rate jumps by $-e$, where $e$ is the deposited density on the receiver. This follows by integrating $\dot e=F-3H(e+p)$ and $\dot H=-F+O(1)$ through a short pulse of fixed fluence with bounded $e,p$. The two receiver constraints on its fixed radius give

$$
e=\frac{\mu_0-\mu}{2a^4(1+H_-)},\qquad H_+=H_- -e.
$$

The sign and normalization include radiation from both identical emitters. The front time is computed before the flash using the static gap tortoise coordinate and the receiver solution $a^2=a_0^2-\tau^2$. The impulsive calculation checks the two source roots and the receiver constraint again after recoil. [Impulse calculation](check.py)

## Exact postpulse turning test

Suppose the receiver retains a constant vacuum density $V$ and conserved radiation $r=C/a^4$. The pressure is $p=-V+r/3$. Write $X=a^2$, $K=V(2+V)$ and $L=\mu+2(1+V)C$. The Friedmann equation reduces to

$$
\dot a^2=G(X)=KX+L/X+C^2/X^3-1.
$$

For $K>0$ and $L>0$ its unique minimum is at

$$
X_*^2=\frac{L+\sqrt{L^2+12KC^2}}{2K}.
$$

A contracting tail bounces at the larger simple zero exactly if its squared radius exceeds $X_*$ and $G(X_*)<0$. At the limiting double root the approach takes infinite proper time. For pure radiation ($K=0$) the right side increases during contraction. For pure positive vacuum ($C=0$) the larger turning root is $[1+\sqrt{1-4K\mu}]/(2K)$. These statements concern ordinary untrapped surfaces that remain separate.

For general conserved constant $p=we$ with $e>0$, set $n=3(1+w)$ and $B=e_{\rm tail}a_{\rm tail}^n$. The corresponding expression is $\dot a^2=2Ba^{2-n}+B^2a^{2-2n}+\mu a^{-2}-1$. For $w\ge-1$ and $\mu>0$, at $n\ge2$ all nonconstant terms increase during contraction and a turnaround is impossible. For $0\le n<2$ the expression is strictly convex in $\ln a$, with a unique minimum and positive limits at both ends. The same outer-root and negative-minimum test applies.

At a fixed impulse, raising the initial radiation fraction raises the density at every smaller radius because radiation grows during contraction and a constant vacuum density stays fixed. This makes $G$ larger at every possible bounce, giving a sharp critical radiation fraction. At a regular mixture bounce its acceleration requires $V(2+V)>2(1+V)r+3r^2+\mu/a^4$. In particular $r<V$ there. If the two sectors remain separately conserved, $r/V$ decreases throughout subsequent expansion. Energy transfer between sectors offers a way to reach radiation domination later.

| Flash, $a_0=2$, $x=0.1$ | First ray on receiver clock | Initial radiation share | Bounce radius | Critical initial radiation share |
| --- | ---: | ---: | ---: | ---: |
| $R_0=1.9979$, $v_0=3$ | 0.00105124 | 20% | 1.86715514 | 25.5242% |
| $R_0=1.997$, $v_0=2$ | 0.00150254 | 10% | 1.90874578 | 21.3205% |

Proper-time integration of the acceleration reproduces the turning radii from the constraint. For these impulsive examples the receiver’s inward speed decreases to zero as it approaches the outer root. The recoiling dust starts inward faster than the receiver and its proper velocity continues decreasing. The surface-separation argument below therefore applies. [Impulse records](results.json)

## Continuous decay after the finite source pulse

For the finite compact-pulse and calibrated-waveform solutions, take the source, receiver, and matter states at the recorded tail, after emission has ended in the adopted continuation. Hold $\mu$ fixed and transfer energy from the vacuum-like surface component to radiation with a constant rate $\Gamma$ measured by the receiver. The closed local equations are

$$
\dot V=-\Gamma V,\quad \dot r=\Gamma V-4Hr,\quad
\dot H=a^{-2}-4(1+V+r)r-2\mu/a^4,\quad \dot a=aH.
$$

The model assumes this decay law and the radiation equation of state. It supplies no calculated particle species, spectrum, equilibrium temperature or dimensional time scale. The initial partition and the rate are inputs. Decay starts at the tail for these tests and proceeds through contraction and expansion. The bounce and the onset of radiation domination are events measured by the solver. Net local energy obeys $\dot V+\dot r=-4Hr$. The code also integrates $\Gamma V a^4$ independently and checks it against the increase in $a^4 r$ at the endpoint.

| Finite tail and $\Gamma$ | Bounce time after tail | What occurs next |
| --- | ---: | --- |
| Compact, 0.05 | 1.62422 | Radiation overtakes vacuum during expansion at 139.14781 |
| Compact, 0.07 | 2.16275 | Expansion stops at 3.61880, before radiation overtakes vacuum |
| Compact, 0.10 | — | Radiation overtakes vacuum during contraction. The simulation reaches $a=1.59997$ without a bounce |
| Calibrated, 0.012 | 3.65319 | Radiation overtakes vacuum during expansion at 655.64702 |
| Calibrated, 0.015 | 5.20580 | Expansion stops at 5.62384, before radiation overtakes vacuum |
| Calibrated, 0.020 | — | The simulation reaches $a=4.32356$ while still contracting |

These are bracketing examples. No monotonic dependence on the rate or exact critical rate is assumed. The two successful cases were integrated for 3,000 units of receiver time after their respective tails. The calculation evolves the trajectory twice, first using $\ln a,H,r$ and the exponential expression for $V$, then using $a,\dot a,V$ and comoving radiation $r(a/a_{\rm tail})^4$. Across all six runs, normalized constraint error stays below $2.0\times10^{-7}$ on the recorded grids. In the scale-factor formulation it stays below $10^{-11}$. [Decay records and trajectories](decay-results.json) · [Equations and solver](decay.py)

## How long does radiation govern expansion?

At a selected point in the expanding solution write $r_*,V_*,a_*$ for the radiation, vacuum and radius, with $e_*=r_*+V_*$. On expansion $e$ is nonincreasing and $a^4r$ is nondecreasing. The constraint bounds $H\le\sqrt{e_*(2+e_*)+\mu/a_*^4}$. If four times this upper bound is less than $\Gamma$, the vacuum-to-radiation ratio keeps falling, since $d\ln(V/r)/d\tau=4H-\Gamma(1+V/r)$. Both selected points pass this test.

The closed-slice curvature correction divided by $2r$ can then grow by at most $(a/a_*)^2$ times its initial value $k_*=1/(2r_*a_*^2)$. The bulk mass correction divided by $2r$ is bounded by $\mu/(2r_*a_*^4)$. The density-squared correction divided by $2r$ is bounded by $(1+V_*/r_*)e_*/2$. Until the curvature bound reaches one percent, the expansion satisfies $H^2\ge0.99(2r)>0$. It therefore cannot stop in that interval, and every finite radius in the interval is reached in finite proper time since $r\ge r_*(a_*/a)^4$. Starting from the computed state, at least $\tfrac12\ln(0.01/k_*)$ e-folds obey these bounds. One e-fold means that $a$ grows by a factor of $\exp(1)$.

| Finite case | Integrated time interval after tail | Integrated e-folds in that interval | Conditional minimum e-folds from interval start | Lower bound on local radiation fraction | Bounds on $H^2/(2r)$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Compact, $\Gamma=0.05$ | 300–3000 | 1.43038 | 8.65 | 99.41% | 0.99–1.00590 |
| Calibrated, $\Gamma=0.012$ | 1000–3000 | 0.94063 | 16.40 | 91.53% | 0.99–1.09254 |

The longer intervals follow analytically from the numerical anchor states and continued validity of the decay model. Numerical extrapolation to their far endpoint is unnecessary. Ordinary surface radiation supplies most of the density there and the expansion rate is close to the linear radiation term. This model leaves open how the initially stored energy, outward motion and decay law arise. It supplies no observational detection of such a phase.

## Surface ordering and exterior validity

After the tail the gap is static and the source continues as inward-moving dust. Its proper radial velocity $v_s$ keeps decreasing. Before a first turnaround, the total receiver density satisfies $e\le e_{\rm tail}(a_{\rm tail}/a)^4$, including during decay, because $d(a^4e)/d\tau=4Ha^4V\le0$. At a chosen lower radius $a_l$, write $C_0=e_{\rm tail}a_{\rm tail}^4$. Throughout the contraction above $a_l$, the constraint bounds $|\dot a|^2\le(2C_0+\mu)/a_l^2+C_0^2/a_l^6-1$. This gives an inward speed bound of 0.868 for the compact receiver versus 3.367 for its source, and 0.434 for the calibrated receiver versus 0.489 for its source. All integrations stop before or at their specified lower radius or the first maximum after a bounce.

On common outward null cuts in the static gap, $dr/du=v(\sqrt{f+v^2}+v)$ strictly increases with local proper speed $v$ at the same exterior radius. A first source–receiver contact would require the initially inner source to move outward at least as fast as the receiver at contact. The speed bounds exclude this before the bounce. During expansion the source remains inward moving while the receiver moves outward. The receiver's lapse function $f=1+a^2-\mu/a^2$ is positive even at the lower radius. The inward source satisfies $dR/du\ge-f(R)/2$, so reaching its future marginal radius requires infinite outgoing coordinate time. This comparison preserves the ordering on every finite null cut used here.

From this directory run the two commands in a repository or archive containing the sibling input studies.

```sh
python -I -B check.py --output /tmp/hdblast-impulse.json
python -I -B decay.py --output /tmp/hdblast-decay.json
```

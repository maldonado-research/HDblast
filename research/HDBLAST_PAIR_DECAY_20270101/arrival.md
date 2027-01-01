# How often do both daughters reach the source?

[Study](README.md) · [Decay law](decay.md) · [Two measurements](inference.md) · [Code](arrival.py) · [Table](arrival.csv)

**At $h=0.1$ the first possible launch would send 31.75% of pairs back with both particles by age 0.516. Weighting by the actual shape of the prepared pulse reduces that fraction to 0.570%.** The first launch carries zero weight. Most of the power comes too late for even a radial ray to make the trip.

## Prepare a test pulse

Use the [absorbing control and geodesic equations](../HDBLAST_BACKSCATTER_20261230/front.md) with its [4,129 input knots](../HDBLAST_BACKSCATTER_20261230/launch.csv). The inner sphere emits a radial pulse. The outer sphere absorbs it and expands. Work to zeroth order in the energy of a tagged pair channel on this geometry. Ignore forces from the products, further collisions and second passages. Lengths and times are in units of the anti-de Sitter radius. Ages $v$ and $T$ are measured on the inner sphere. The outgoing null label $v$ also marks the event on the outer sphere at which the pair starts its return.

Prescribe the **pair production history** proportional to $L(v)/C(v)$, where $L$ is the emitter luminosity per solid angle and $C=d\tau/dv$ gives the receiver clock. This has the shape of the incident energy per unit label at the receiver. All parents have the same rest energy. Normalize the number of prepared decays over $0\le v\le0.516$ to one, even when imposing an earlier deadline. This tests transport conditional on decay. The [driven wall calculation](resonance.md) shows why an actual pulse can have a different profile. Changing $h$ with fixed couplings also changes the rate of making pairs.

Treat each emitted pair as an incoherent draw from the local distribution with common tangential momentum magnitude and opposite tangential directions. Each daughter propagates on a null geodesic. This conversion of quantum phase space to rays assumes short wavelengths, a locally flat production region and sufficient averaging. Very soft modes, modes near grazing, finite size and time-dependent mode mixing can require a wave treatment. The limit here takes the local continuum and geometric optics first. Both hits can occur at different times and places on the inner sphere.

## A single angular cut tests the pair

Use a fixed departure $v$ and deadline $T$. In the gap $6m_{\rm bulk}>R^2$ throughout the numerical control, so the [ordering argument](../HDBLAST_BACKSCATTER_20261230/front.md) gives a single threshold $\mu_c(v,T)$ for reaching the source first by $T$. For a radial ray the last possible launch $V(T)$ is unique. A later radial departure is behind the earlier one because the earlier ray separates inward from the timelike receiver and radial geodesics cannot cross one another. Once it passes the timelike emitter, an inward radial ray stays on its inner side in the continued metric.

Let $s=\sqrt{1-\mu_c^2}$. Sort the shares of parent energy into $w\le1/2$ and $E=1-w$. Use the common tangential magnitude $k$ in parent-mass units. The normal momenta are $q=\sqrt{w^2-k^2}$ and $p=\sqrt{E^2-k^2}$. A hit requires $k$ below the daughter's energy times $s$. Thus

* both arrive for $k\le ws$,
* at least one arrives for $k\le Es$,
* just the more energetic one arrives for $ws<k\le Es$.

Always impose $k\le w$. The Jacobian of $(w,k)\mapsto(q,p)$ has magnitude $k/(pq)$. After setting $k=w\sin a$, the ordered [pair probability](decay.md) is

$$
 dP=\frac{2}{Z_h}\frac{k^2}{p}F_h(q)F_h(p)\,dw\,da,\qquad
 0<w<1/2,\quad 0<a<\pi/2 .
$$

Integrate the two indicators and the sum of energy shares in hits. Call the three results $a_s,b_s,w_s$. The mean probability for one randomly labeled daughter to arrive is $(a_s+b_s)/2$. A control formed by drawing two such labels independently at the **same departure** has both-hit probability $(a_s+b_s)^2/4$. Average this square over launch times. Squaring after averaging would change the control. Shuffling preserves the individual hit law at fixed departure while discarding event-level conservation. It is a statistical comparison.

## The leading edge has a different power for shuffled pairs

For each fixed $h>0$ and small $s$,

$$
 (a_s,b_s,w_s)=s^3(A,B,W)+o(s^3),\qquad
 (A,B,W)=\frac{2}{3 Z_h}\int_0^{1/2}
 \frac{F_h(w)F_h(E)}{w E}\,(w^3,E^3,w^4+E^4)\,dw .
$$

Indeed, integrate in $k$ and put $k=s x$. Each $F_h(p)/p=p/(p^2+h^2)$ is bounded, as is its counterpart at $q$. Extend the integrand by zero past $k=w$. Dominated convergence then gives the coefficients, including the soft end. This proof excludes $h=0$. As a consistency check $W=2C_h/(3Z_h)$ from the one-particle density. Both daughters pass the same small tangential momentum test. Two independent draws must pass two such tests, so their joint probability starts at $s^6$.

The first possible radial return is $T_*=0.22245062\ldots$. For small $\Delta=T-T_*>0$, the [angular delay](../HDBLAST_BACKSCATTER_20261230/front.md) gives
$T_{\rm hit}=T_*+S v+\beta(1-\mu)+o(v+1-\mu)$ with $S,\beta>0$. Consequently $s^2$ starts as $2(\Delta-S v)_+/\beta$. Suppose the prepared pair density starts as $J_N v^N$, $N>-1$. Then the three cumulative fractions have the leading term

$$
 J_N(A,B,W)\left(\frac{2}{\beta}\right)^{3/2}
 \frac{\mathrm B(N+1,5/2)}{S^{N+1}}\,\Delta^{N+5/2}.
$$

Here $\mathrm B$ is Euler's beta function. The shuffled both-hit fraction starts at power $N+4$, obtained by replacing $3/2$ by $3$ in the angular power and $(A,B,W)$ by $(A+B)^2/4$. The ratio of both to any for the real pairs tends to $A/B$. This limit is $0.0612723$ at $h=0.1$ and $0.1305972$ at $h=1$. For the interpolated pulse $N=1$ within its first cell. A smooth quadratic preparation instead gives $N=2$. An empty resonator driven by an envelope starting as $v^{N/2}$ has a mode amplitude starting as $v^{1+N/2}$, adding two to the power of the pair production rate at fixed finite width. Prompt elastic power must be separated for these predictions to apply. An exactly radial pair component on a [compact sphere](symmetry.md) can change the leading power again.

## Results for the whole pulse

All but the last column give percentages of all prepared events or of all their launch energy. The last column conditions on at least one hit.

| Deadline | $h$ | Both | At least one | Shuffled both | Launch energy in hits | Both given any |
|---:|---:|---:|---:|---:|---:|---:|
| 0.300 | 0.1 | 0.002029% | 0.013869% | 0.000738% | 0.010552% | 14.627% |
| 0.300 | 1 | 0.006272% | 0.024747% | 0.002778% | 0.018931% | 25.345% |
| 0.516 | 0.1 | 0.569994% | 2.334666% | 0.378895% | 1.753239% | 24.414% |
| 0.516 | 1 | 1.484838% | 3.691746% | 1.140474% | 2.924133% | 40.220% |

The last radial labels are 0.01898624 and 0.08133333. Only 0.1461% and 8.1972% of the pulse respectively are eligible. The launch energy column gives the shares at the point of production. Actual received energy requires frequency shifts along both rays. The finite deadlines do not obey the [infinitesimal count bound](inference.md).

## Numerical checks

The calculation integrates the previous control by fourth-order Runge–Kutta on every input interval. It solves for the last radial label and for the angular threshold by matching the inverse radius to that of the emitter at the deadline. It checks the boundary rays for a first hit at the sampled times, verifies positive inward crossing speed and checks the published initial cutoff at 0.516. A trial ray during root finding may be continued beyond a wall. The probability integral splits at $w=s/(1+s)$ where the hard cut first clips the physical domain. A squared sine maps both endpoints for the energy quadrature.

The code samples fractions uniformly in $\sqrt{1-v/V}$, interpolates with six adjacent samples and integrates against $L/C$ by three-point Gauss quadrature per input cell up to the cut. Increasing the background subdivisions from one to two, interpolation intervals from 20 to 40 and angular and energy orders from 32 to 56 changes the tabulated quantities by less than $10^{-6}$ relatively. The small-cone calculation is checked at $s\simeq10^{-4}$ and the total normalization against the independent decay calculation. These comparisons estimate numerical stability for this input. They cannot quantify the error from modeling a quantum source by rays.

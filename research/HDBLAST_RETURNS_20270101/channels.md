# Two thermal responses give opposite outcomes

[Overview](README.md) · [Scattering law](opacity.md) · [Geometry](focusing.md) · [Pressure budget](retention.md) · [Integer integration](channels.py)

At a fixed target of 99% of the opening comoving radiation energy, a short hot-bath response time fails and a sufficiently long one passes in this prescribed transport model. The comparison includes the gravitational response and all allowed visits. A numerical [ray calculation at fixed expansion](visits.md) gives more detailed estimates under stronger approximations.

## The comparison

Use the opening boxes, gravity, thermal normalization and transport assumptions of [the grey calculation](retention.md). In this test put all opening energy on the wall in radiation, including the tiny residual, and take zero coherent mean field thereafter. Apply the opening boxes after this transfer, as checked in [opening.py](opening.py). Then $\rho=r$, $K=0$ and $W=1-Q+I$. The thermal channel is one combination of modes across the two faces. The [reciprocal linear receiver](opacity.md) has bulk spring time $\tau=.00343$, hot response time $h=\tau_E$, $\gamma=10$, $\Gamma=.05$ and $m^2=260/3$. Here $m$ denotes the field mass. Time is in units of the bulk length with light speed one.

Take its stationary **power** transmission as the local instantaneous probability for both emission and absorption. This is a model of incoherent transport, even for grazing rays. The parameter $h$ changes the frequency response. It does not schedule a literal waiting period for each collision. The model ignores transient energy in the boundary, phase memory between visits, and fluctuations of the metric. Its applicability for very long response times, short flights or very small normal momenta is uncertain. The earlier pulse trajectory supplies initial data only. A reciprocal replacement would also affect the original pulse.

| Hot response time | What is bounded | Consequence at first $H=.01$ |
|---|---|---|
| $0$ | More than .0123 emitted beyond the return cone | $W_c<.9879$ |
| $[0,.00075]$ | More than .0110 beyond the cone | $W_c<.9892$ |
| $[.00225,\infty)$ | Less than .0092 emitted in total | $W_c>.9908$ |
| $.00343$ | Less than .0062 emitted in total | $W_c>.9938$ |

All entries use opening comoving radiation energy as the denominator. Beyond the cone means unable to return **by this cut**. The two ranges are sufficient conditions. The calculation leaves the intermediate interval open.

## Why ranges of response times can be tested

Set $\Delta=m^2-q^2$ for inward normal momentum $q=\omega a$ and wall frequency $\omega$, both in bulk units. Write

$$
 u=(\Delta,q(\gamma+\tau\Delta)),\qquad
 v_0=(\Gamma,q\tau\Gamma),\qquad
 P_0=|u|^2,\quad M_h=|v_0+h u|^2.
$$

The [transmission formula](opacity.md) simplifies because $4\gamma\Gamma=2$. For $q>0$ it gives

$$
 \mathcal A^{-1}=\tfrac12+D/\omega+E_h\omega,\qquad
 D=P_0/(2q),\qquad E_h=M_h/(2q).
$$

The determinant of $u$ and $v_0+h u$ is $-q\gamma\Gamma$, so $D E_h\ge1/16$. This gives an upper bound on emission at all lags using only $D$. Convexity of $M_h$ gives an upper bound on inverse transmission throughout the short interval from the two endpoint values.

For the long interval, $M_h$ increases once $h>|v_0|/|u|$. In fact $|v_0|/|u|<\Gamma/75$. To see this, set $v=q^2$ and $c=\gamma+\tau m^2$. Then

$$
 P_0-75^2(1+\tau^2 v)=\tau^2 v^3+(1-2\tau c)v^2
 +(c^2-2m^2-75^2\tau^2)v+m^4-75^2 .
$$

The quadratic after removing the cubic term has positive leading coefficient and negative discriminant. Thus the transmission at $.00225$ bounds that at every larger lag from above. This pointwise comparison needs no monotonicity assumption about the coupled wall history.

## The integral and its numerical bounds

On an interval starting at opening, provisionally take $.123\le y=s^2H\le.129$ and $.98\le W\le1.001$. Then $395\le\Theta_{\rm eff}=\Theta_a W^{1/4}\le400$. Changing the angular variable to $q$ in the thermal power measure and using $dt=s\,ds/y$ gives

$$
 Q=\frac{B}{2\zeta(5)\Theta_a^5}
 \int \frac{s^5 ds}{y}
 \int_0^\infty \frac{\omega^2\,d\omega}{\exp(\omega s/\Theta_{\rm eff})-1}
 \int_0^\omega q\,dq\,\sqrt{1-q^2/\omega^2}\ \mathcal A(\omega,q,h).
$$

The temperature power in the unfiltered radiation rate cancels that in the normalization of the Planck distribution. The occupation still changes with temperature. Using $\mathcal A=1$ recovers $dQ/ds=4B W^{5/4}/y$.

[channels.py](channels.py) evaluates upper and lower sums with integers and fractions. Printed floats are diagnostics. The comparisons use the unrounded rational values.

* Enclose the scale interval from 1 to 3.592 in steps of .008, the frequency range from 1 to 16000 and normal momenta from .01 to 16000 in geometric cells with ratio close to $91/90$. The grid explicitly rounds the endpoints. Bound the thin strip below .01 by unit transmission in the upper sums. A cell intersecting $q=\omega$ may contribute its full volume to the upper sum.
* Enclose both squares of each vector component using the endpoints and zero when inside. Use integer square roots for the angular factor and integrate $s^5,\omega^2,q$ exactly over each rectangular cell. For lower sums include only cells wholly inside $q\le\omega$, ending by $s=3.58$, with $q_{\rm low}>\omega_{\rm high} c(s_{\rm left})$ for the decreasing [return cone](focusing.md). This selects radiation certain to miss the deadline.
* At the extreme values of $x=\omega s/\Theta_{\rm eff}$ use $e^{\pm x}\ge(1\pm x/N)^N$, $N=2^{32}$, with 32 squarings rounded down to multiples of $10^{-40}$. A lower bound on $e^{-x}$ bounds the occupation from below. A lower bound on $e^x$ bounds it from above.
* For $\omega<1$ one has $x<.01$, and $\omega>16000$ implies $x>40$. Their combined Planck weight is below
  $[.01^4/4+(40^4+4\cdot40^3+12\cdot40^2+24\cdot40+24)/(e^{40}-1)]/24$.
  The unfiltered integrated prefactor is below 17. The code adds $10^{-7}$ to each upper sum, checks that allowance with a truncated exponential series and bounds $\zeta(5)$ by 20 terms and an integral remainder.

The all-lag upper sum is below .019. The two lower sums for emission outside the cone exceed .0123 and .0110. The upper sums for the matched and long responses are below .0062 and .0092 respectively.

## Why the provisional ranges hold

Only the all-lag upper sum is needed initially. Every ray returns at most 1.0072 times its emitted comoving energy as heat by the [all-visit bound](retention.md). Thus

$$
 .98<1-.019\le W\le1+.0072\cdot.019<1.001.
$$

Even with directional emission, the original impulse costs at most one per unit energy, and all contacts combined cost less than .2381 more. With $r_* = .00826831\cdot1.001$, the expansion estimate becomes

$$
 .128164<.12886025-\frac{r_*^2}{2\cdot.123}
 -1.2381\,r_*\, .019-10^{-48}\ \le y\le H_a<.129 .
$$

The last subtraction covers curvature. Both provisional ranges therefore hold until the cut for every solution regular through it. In particular $s_c>\sqrt{.128164/.01}=3.58$, justifying the lower integration limit on the **extent** of the history.

Finally, write $Q_{\rm out}$ for emission outside the allowed cone. Then $I\le1.0072(Q-Q_{\rm out})$, so

$$
 1-Q\le W_c\le1-Q_{\rm out}+.0072\cdot.019.
$$

Inserting the sums proves the table. This comparison does not rely on truncating a reflection sequence, simulating a particular interior spacetime, or identifying a measured cosmological threshold.

## Sensitivity to the thermal law

Suppose the actual differential thermal power lies between 95% and 105% of the prescribed value at the **same local state**, independently at each time, frequency and angle. Keep the ray and pressure assumptions. The emission bound becomes $.01995$, which still closes the temperature and expansion estimates. The short-response lower bound outside the cone becomes $.01045$, and the long-response upper bound on total emission becomes $.00966$. Therefore

$$
 W_{c,\rm short}<1-.01045+.0072\cdot.01995<.9897,\qquad
 W_{c,\rm long}>1-.00966>.9903 .
$$

The checks in [channels.py](channels.py) include these inequalities. Five percent is an assumed tolerance. No microscopic error estimate establishes such accuracy. A shift of radiation into new directions, coherent amplification, nonelastic scattering or additional sources can violate the assumptions.

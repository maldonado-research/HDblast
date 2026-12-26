# Steering the rays while keeping emitted power fixed

[Study](README.md) · [Calculation](steer.py) · [Polar equations](polar.md) · [Material model](../HDBLAST_JOINT_EMISSION_20261219/modes.md)

A time-dependent angular distribution can change the received pulse even when the emitter's energy loss and the first arrival are fixed. In the example below a peak tilt of about **4.28 degrees** reproduces the earlier increase of **5.68%** in mean incident flux. The radiation density at closing rises by about **0.028%**. In the [earlier radial example](../HDBLAST_JOINT_EMISSION_20261219/aperture.md) the same mean accompanied a decrease of about 12.45%.

The tilted rays form a classical distribution concentrated at one radial cosine with uniform azimuthal directions. The example requires the surface to prepare that distribution. It makes no claim about a microscopic apparatus, the entropy of a physical beam or plasma formation at the receiver.

## A fixed schedule

Use the [polar calculation](polar.md) with $J_e=F=\Sigma(g-8\Sigma)$ throughout. Set the normal stress $P_e=cF$ and $c=1-\delta b(u)^2$ for $0\le\delta\le0.01$, where $u$ is proper time since emission began. Take
$$
 b(u)=
 \begin{cases}
 0 & u\le0.52,\\
 \sin^2[\pi(u-0.52)/0.16]&0.52<u<0.60,\\
 1 &0.60\le u\le0.635,\\
 \cos^2[\pi(u-0.635)/0.124]&0.635<u<0.697,\\
 0 &u\ge0.697.
 \end{cases}
$$
The angle $2\arcsin(\sqrt{\delta/2}\,b)$ and its first derivative are continuous. All signals agree through the first radial return at $u\simeq0.5049094$. The schedule runs on the emitter's own clock. There is no need to send advance information from the receiver.

Use the one-unit exposure starting at wall age 3.671418026706, as in [the polar comparison](polar.md). The arrival of the first particle is common, so both clock conventions there coincide. Ratios use the uninterrupted radial reference.

| Peak deficit $\delta$ | Peak angle | Emitter time seen at opening | Emitter time seen at closing | Mean flux ratio | Closing density ratio |
|---:|---:|---:|---:|---:|---:|
| 0 | 0° | 0.650000 | 0.705351 | 1 | 1 |
| 0.00278788 | 4.2793° | 0.647991 | 0.705351 | 1.056824 | 1.000276 |
| 0.01 | 8.1096° | 0.641375 | 0.705351 | 1.240092 | 1.000992 |

Rays emitted around the opening are delayed. Later rays travel more nearly radially, bringing the emission time at closing close to the reference. The exposure therefore samples a broader range of emitter times. The calculation includes the changes in received energy per particle and expansion. The amplified mean does not imply extra energy at launch.

## Why the rays remain ordered

The following conservative estimates also cover the constant-cosine trials with $0.95\le c\le1$ in [polar.py](polar.py). The constants refer to the specified radius and mass interval $0<m\le8$. Use $B_e=\sqrt{f_e}>1.33$, $F<0.205$, $h=e^2(1-c^2)/f_e<0.18$, and $v^2=1-h(1+z^2-mz^4)>0.87^2$ for $0\le z\le1/e$. Since $\max_x|4\sin^3 x\cos x|=3\sqrt3/4$, one has $|c'|<0.33$ with the derivative taken in emitter time.

Integrate the equation for $W$ over an inverse-radius interval at most $1/e$. Dropping the $-h^2z^4$ contribution when bounding the decrease, and using $W_e=c/(4e^3 f_e\alpha F)$, gives
$$
 1-\frac{W}{W_e}\le
 \frac{2\alpha F h}{c(0.87)^3}
 +\frac{e c\max(c',0)}{B_e(0.87)^3}
 <0.81 .
$$
Thus the inverse time map stays regular and consecutive outgoing labels do not overlap. The radial velocity bound also prevents turning.

The wall comparison begins at $z\le0.406$ after the common radial launch flight. There $0.947<D=1+z^2-mz^4< (9/8)^2$, using the endpoint minimum of $1+z^2-8z^4$. The wall expands. While $\beta=H/S<v$, dividing the energy equation by the mass equation gives
$$
 \frac{dY}{-dm}=\frac{S-vH}{2D}\le\frac{1}{2S}\le\frac49 .
$$
Starting at $Y=0$, the mass interval implies $Y\le32/9$ and $S\le9/8+(32/9)(0.406)^4$. Consequently $\beta^2=1-D/S^2<0.61^2$. The inequality holds at onset and stays strictly inside the assumed range by continuity. Every encounter is transverse. This does not imply that every ray emitted at arbitrarily late times reaches the wall.

## A material requirement

For the steered family take $\alpha=c$ and the [stationary junction](../HDBLAST_JOINT_EMISSION_20261219/junction.md). The required surface pressure is $p_e=\Sigma-2V$ with
$$
 V=\frac{(1-c)eF}{6B_e},\qquad
 \frac{V'}{J_e}=\frac{e}{6B_e}
 \left[-c'-(1-c)\left(g-16\Sigma+\frac{2eF}{B_e}\right)\right].
$$
The store starts empty and returns to zero, and $V\ge0$ throughout. Using $|g-16\Sigma|<2.56$, $1-c\le0.01$ and the previous bounds gives $|V'/J_e|<0.082$ and $|p_e'|=J_e|1+2V'/J_e|<0.239$. These are uniform bounds. The tighter estimates in the table are numerical and restricted to the steering interval.

If the thermal component plus low-entropy store of the earlier study is imposed, the necessary local entropy current obeys $T_{\rm mat}j_{\rm loc}/J_e\ge1+V'/J_e$. Here $T_{\rm mat}$ is the material temperature.

| Peak deficit | Estimated peak $V$ | Peak required entropy ratio | Peak absolute pressure rate during steering |
|---:|---:|---:|---:|
| 0.00278788 | $7.7360\times10^{-5}$ | 1.01193 | 0.17588 |
| 0.01 | $2.7749\times10^{-4}$ | 1.04280 | 0.18130 |

The earlier [thermal force exclusion](../HDBLAST_JOINT_EMISSION_20261219/junction.md) assumed stored energy at least $0.019789253845$ and a passive continuum of thermally occupied ports. The present trial has a much smaller storage demand. A bounded transmission on a continuous thermal hemisphere cannot form this ideal beam exactly, since the chosen angle has zero measure. Broadening the distribution would require solving the multistream transport and force problem again.

## Numerical checks

Run **python3 -IB steer.py** with [polar.py](polar.py), SciPy and NumPy. The program checks the elementary margins with rational arithmetic, splits the trajectory at the four steering transitions and at both exposure boundaries, and solves for a numerical match to 1.0568242627433. It separately checks the integral of $V'$ over steering and estimates peaks on each smooth segment. Doubling angular-path quadrature from 16 to 32 nodes and halving the maximum log-radius step changed the displayed clock, density and flux comparisons by less than $10^{-9}$. This is a refinement check without certified integration error.

As a local diagnostic, one-sided differences at $\delta=0.0002,0.0001,0.00005$ with two extrapolations give approximate slopes of **18.8036** for the mean ratio and **0.09907** for the closing density ratio per unit $\delta$ at zero. Since $\delta=1-\cos\theta_{\max}$, the leading small-angle effect is quadratic in radians. The finite-amplitude example uses the full equations. No claim of a unique match or globally optimal schedule is made.

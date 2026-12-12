# Checking the interaction along both families of light rays

[This calculation](check.py) uses the two proper clocks as null labels. It solves for both moving surfaces and the region between them by alternating integrals in the two null directions. It reads the earlier launch data and potential. It does not read any output from the [outgoing calculation](../coupled/).

## Two independent paths to the mass and radius

Let $s$ be the donor time labeling an outgoing ray. Let $y$ be the receiver time from first light labeling a returning ray. Their intersection has radius $\rho(s,y)$ and local mass $\mu(s,y)$. Use the five-dimensional metric and definitions

$$
d\ell_5^2=-\Omega^2\,ds\,dy+\rho^2d\Omega_3^2,\qquad
A=-2\rho_s/\Omega^2,\quad C=2\rho_y/\Omega^2,\quad
f=1+\rho^2-\mu/\rho^2=\Omega^2 A C,\quad D=2\rho_y=f/A.
$$

For two separately conserved, radial dust streams, $T_{ss}=P(s)/\rho^3$ and $T_{yy}=q(y)/\rho^3$, with $T_{sy}=0$. Here $P$ is the outgoing power of one donor and $q=a^3 L/2$ is the power returned from one face of the receiver. The mass derivative and Hessian in the [junction derivation](../donor.md) imply

$$
\mu_s=-4P C,\quad \mu_y=4q A,\qquad
\rho_s=-f/(2C),\quad \rho_y=D/2,\qquad
\rho_{sy}=-\tfrac12\Omega^2(\rho+\mu/\rho^3).
$$

Subscripts on $\rho$ and $\mu$ in these equations mean partial derivatives. The mixed equation and the null constraint on $C$ give the transport equations

$$
(\log D)_s=-(\rho+\mu/\rho^3)/C,\qquad
(\log C)_y=-4q/(\rho^2 D).
$$

We integrate $\rho$ and $\log D$ along incoming rays from the receiver. We integrate $\mu$ and $\log C$ along outgoing rays from the donor or the initial return front. As an additional check, we reconstruct $\rho$ in the outgoing direction and $\mu$ in the incoming direction. This compares the fields at interior points as well as their values on the boundaries.

## Where the two clocks meet

Write $y=Y_w(s)$ for the receiver on each outgoing cut and $y=Y_d(s)$ for the donor once returns reach it. The timelike normalization of the first curve gives $\Omega^2=Y'_w$, while the second gives $\Omega^2=1/Y'_d$. For $B_\pm=\beta_g\pm v$ at the donor and $W_\pm=a(1+e\pm H)$ at the receiver, the resulting boundary data are

$$
D_w=W_+,\quad A_w=W_-,\quad C_d=B_+,\quad
Y'_w=W_+/C_w,\quad Y'_d=B_+/D_d=A_d/B_- .
$$

The signed incident drive uses $g=1/Y'_w$ as its clock factor. Return power in the donor frame is $Q(s)=q(Y_d)[Y'_d]^2$. Both timelike boundaries respond to the new powers on each iteration. In particular the source inertia includes the integral of $Q$ and its acceleration includes the inward impulse of both $P$ and $Q$. Only the original oscillators supply outgoing power.

Before first return the donor has $Q=0$. The limiting first return ray $y=0$ obeys $d\rho/ds=-f/(2B_+)$ with $\mu=\mu_d$ and $\rho(0,0)=a_{\rm front}$. Its first intersection with the donor determines $s_f$. For $s<s_f$ set the lower integration limit to $y=0$ with $C=B_+$ and $\mu=\mu_d$. For $s\ge s_f$ that limit is the moving donor $Y_d(s)$.

## Numerical method

1. Initialize with zero return to the donor, zero attenuation in $C$ and a provisional clock $Y_d=\max(0,s-s_f)$. Initialize the radius with $a_{\rm front}$ and the mass increment from each donor cut with zero.
2. Solve the source and receiver equations by DOP853 using the previous estimates of return amplitude and attenuation. The timelike solves use the common parameter $s$. The receiver evolves its mass by the local flux equation and checks the gravitational constraint separately.
3. Represent the strip on a tensor grid of $s_i$ and $y_j=Y_w(s_j)$. The receiver is the diagonal. Integrate the two pairs of transport equations and update $Y_d$ using $B_+/D_d$. Update the signed return amplitude by interpolating the wall amplitude to this clock and multiplying by $Y'_d$. Square the result for the next donor solve.
4. Repeat for seven iterations. The change of the entire grid of radii, masses relative to the donor, log attenuations and donor clock between the last two iterations is below $10^{-10}$ in these runs. This measures numerical convergence of the iteration. It does not prove uniqueness of the continuum solution.

The code integrates quartic interpolants over four-interval blocks. The piecewise uniform mesh refines the pulse onset and the beginning of the return. The integrations in $y$ use $dy=Y'_w(s_j)\,ds_j$ on the sampling grid. The rectangular arrays extend through the moving boundaries to support interpolation and subtraction of antiderivatives. Only points between the lower limit and $Y_w(s_i)$ are interpreted physically. The two reconstructions are compared inside that strip. We use local quintic interpolation to sample a value on each row and quintic splines for the one-dimensional functions.

## Results and scope

| Quantity | Center | Offset |
| --- | ---: | ---: |
| First contact $s_f$ on donor clock | 0.001229824 | 0.001235267 |
| Earliest possible reply $Y_w(s_f)$ | 0.000771703 | 0.000776630 |
| Incident energy received by that reply | 80.36% | 78.39% |
| Last departure from the receiver that reaches the donor by the end of its emission | 0.006546487 | 0.006543242 |
| Time of the last direct ray at the receiver | 0.008452912 | 0.008451855 |
| Proper energy absorbed by one donor during emission | 0.001903283 | 0.002803780 |
| Mass at receiver on final outgoing cut | 9.43584004 | 9.45409235 |
| Mass at donor on same cut | 9.43559259 | 9.45384598 |

The first-contact ray has zero limiting amplitude. The reply times are propagation limits. The model absorbs the return into donor inertia without a second burst from the oscillators. Changes of the clocks and gravitational field can affect energy measurements even before a reply from the donor.

As a diagnostic on each returning ray, $(\log A)_s=-\mu_s/(\rho^2 f)$. The ratio $A_d/A_w$ on the limiting first ray is 1.02092 and 1.02040, respectively. On the rays reaching the donor at $s_f+0.0002$ the ratios are 1.02209 and 1.02070. These are changes of a geometric factor. The actual power measured by the donor also depends on $B_-$.

With 512 intervals per direction, the maximum absolute discrepancy between the two reconstructions of the mass was below $7\times10^{-8}$ in both runs. With 1,024 intervals it was below $1.5\times10^{-9}$. The radius discrepancy on the finer grid was below $3\times10^{-13}$. Numerical residuals do not give certified error bounds. The solution here ends on the last outgoing ray from the specified emission interval. The later motion requires a separate continuation.

[All numerical results](results.json) use **mu_s** for the local mass on the donor, **mu** for the receiver mass, and **p_d**, **p_w** for the geometric factors $A_d,A_w$. The two masses refer to the same outgoing cut at the top level. For the **front_ray** and **interior_ray** records they refer to the same incoming cut. The clock **y_d_end** gives the last departure in the table, while **last_label** specifies the outgoing ray at that departure.

From this directory run `python -I -B check.py --research ../.. --output /tmp/double-null-results.json`.

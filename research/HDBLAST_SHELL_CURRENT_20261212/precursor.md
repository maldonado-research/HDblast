# Checking the electric field before the reference crossing

Over the entire interval **$-1024\le s\le0$**, the projected conformal electric amplitude $v$ stays above 0.99011 and below 1 on each of four interpolated histories. The wave and inherited reservoir together remain below 8.155 in the units below. These statements concern specific interpolants of the passive-current model. They do not bound the discretization error in the original simulation or the behavior of a field that responds to a different current.

## Inputs and normalization

Use the two launches at 8,192 and 16,384 steps from [the local field study](patch.md). Before the reference crossing the original passive current $\nu=320000$ is still active. The density threshold $r_*=10^{-25}$ counts only the $n=3$ wave. Set $\epsilon=2r_*$. For each crossing let $t_*$ be the root within the first sampled upcrossing bracket of

$$
|X(t)|^2+|Y(t)|^2=\epsilon a(t)^4.
$$

Use $s=\lambda(t-t_*)$, $\alpha=a/a_*$ and $p=Y_*/|Y_*|$ fixed at the crossing. The dimensional constants in [patch.py](patch.py) give $452000000<\lambda=\Omega L<453000000$ by comparing fourth powers. Put

$$
d=a_*^2\sqrt{\epsilon},\qquad x=X/d,\quad y=Y/d,\quad
v=p\cdot y,\qquad
W+Z=\frac{(|X|^2+|Y|^2)/2+Z_{\rm raw}}{d^2}.
$$

Here $Z_{\rm raw}$ is the cumulative conformal reservoir in the earlier solver. At $s=0$, $Z$ is the previous reservoir $Z_0$ in the local study. The total $W+Z$ is a physical energy density multiplied by $\alpha^4/E_0^2$. The projected physical electric field in units of $E_0$ is $v/\alpha^2$. Define the dimensionless potential increment $b$ by $db/ds=v/\alpha$. Its additive constant is arbitrary. This $b$ is unrelated to the receiver port coefficient.

## How the enclosure works

[The data](precursor.json) retain each knot time, six values $(a,X_1,X_2,Y_1,Y_2,Z_{\rm raw})$ and their $t$ derivatives from the earlier equations evaluated on the corresponding numerical state. The inputs are the exact rationals recovered from their binary64 values. The curves join each consecutive pair of knots by cubic Hermite interpolation in $t$. No assertion about derivatives between knots is taken from the differential equations.

For a cubic $g$ on any closed subinterval $[l,r]$, set $h=r-l$. The Bernstein coefficients of the restricted cubic are

$$
c=\big(g(l),\ g(l)+hg'(l)/3,\ g(r)-hg'(r)/3,\ g(r)\big).
$$

The derivative coefficients are $3(c_{i+1}-c_i)/h$. Both sets bound the corresponding functions by their extrema because the Bernstein basis is nonnegative and sums to one. On the last piece all four wave components are positive and increasing and the radius decreases. The crossing function therefore increases strictly. The script checks both signs and uses 60 exact bisections to bracket the unique root on this piece.

The time and state intervals also include the nearby numerical reference values recorded in [patch.json](patch.json). The covered interval in $t$ starts at the lower crossing bound minus $1024/452000000$ and ends at the upper crossing bound. Restrict every intersecting cubic to that interval before computing bounds. The 8,192-step histories each use two pieces. The 16,384-step histories each use three.

For $P=Y\cdot Y_*>0$, use the exact identities

$$
v^2=\frac{P^2}{|Y_*|^2\epsilon a_*^4},\qquad
\frac{dv}{db}=\frac{\alpha}{\lambda}\frac{(dY/dt)\cdot Y_*}{P},\qquad
\frac{d\alpha}{db}=\frac{\alpha}{\lambda v}\frac{da/dt}{a_*}.
$$

The script verifies positivity of the interpolated components, bounds the numerator and denominator separately and takes square roots outwards to multiples of $10^{-20}$ using integer square roots. It bounds the absolute derivatives by summing absolute contributions in the numerator. All inequality checks use fractions. The JSON decimal summaries are for display.

## Joint bounds

[The checker](precursor.py) verifies both the relaxed envelope and the tighter inequalities in the last column. The last row applies at **both endpoints** and throughout the interval.

| Quantity | Relaxed envelope | Checked margins |
|---|---:|---:|
| $\alpha$ | $[0.99999,1.00001]$ | $(0.99999999,1.00000004)$ |
| $v$ | $[0.98,1.01]$ | $(0.99011,1)$ |
| $\lvert dv/db\rvert$ | $\le4\times10^{-5}$ | $<9.76\times10^{-6}$ |
| $\lvert d\alpha/db\rvert$ | $\le10^{-9}$ | $<3.05\times10^{-11}$ |
| $W+Z$ | $\le8.3$ | $<8.155$ |

Run `python -I -B precursor.py` to verify the archived interpolants. Pass the prepared Cloud 5 root as the only argument to regenerate the four launches, compare the knots and repeat the rational checks on the regenerated data. A floating-point comparison tolerance is used only for replay agreement. Both sets must separately meet the displayed rational margins.

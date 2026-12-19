# If entropy per emitted energy grows at low power

[Entropy balance](entropy.md) · [Pressure history](cost.md) · [Numerical checks](entropy.py)

A bound on entropy **per unit energy** could fail near zero power. For example, a channel whose maximum entropy current scales as the square root of its power has an unbounded ratio of entropy to energy as the power vanishes. Does this restore the pressure optimum?

## A test at shutoff

Within the [two-component model](entropy.md) let $J=-\Sigma'$ be outward power per source area. On the downward pressure ramp with $p_e'=-P$, the conversion rate is $V'=(P-J)/2$. Consequently
$$
 T j_S\ \ge\ (P+J)/2 .
$$
As the predicted shutoff approaches, the required product is bounded below by $P/2>0$. **Any local bound $T j_S\le F(J)$ with $F(J)\to0$ as $J\downarrow0$ excludes this ramp all the way to shutoff.** There would be a whole interval of violation, so excluding the instant of contact makes no difference. This test alone permits a more gradual approach to zero. A nonlocal entropy reservoir or extra currents would change the balance.

## An integrated budget

For an explicit diagnostic assume the dimensionless bound
$$
 T_* j_S\le \Gamma J_*\left(J/J_*\right)^\nu,\qquad 0<\nu<1 .
$$
Here $J_*=f(\Sigma_*)$ is the initial power per area at return and $T_*$ the corresponding temperature. The constant $\Gamma$ would have to follow from a microscopic model and its number of channels. For illustration, a fixed set of ideal unidirectional bosonic channels at zero chemical potential has power proportional to the square of a common channel temperature and entropy current proportional to that temperature, giving $\nu=1/2$. See [Nation, Blencowe and Nori, section 3](https://arxiv.org/html/1009.3974#S3), particularly equations 16, 17 and 19. Ideal equilibrium massless emission into four spatial dimensions would give $\nu=4/5$ by the corresponding fifth and fourth powers. The angular distribution of that example would also require revisiting the radial geometry. Both powers are illustrative assumptions on a local flux ceiling. No Hawking process, blackbody spectrum or continuum of equilibrium modes is implied by the shell metric.

### A concrete exclusion

Suppose every emitting channel carries the ideal one-way, zero chemical potential bosonic currents of that paper at the **material temperature** $T$ during emission, with no further entropy channel. In physical units each contributes $\dot E=\pi k_B^2 T^2/(12\hbar)$ and $\dot S=\pi k_B^2 T/(6\hbar)$. Then $Tj_S=2J$, even if the number of emitting channels varies. The [first comparison](entropy.md) with $C=2$ bounds the mean ratio by approximately **1.032916**, short of 1.056824. Even changing pressure arbitrarily fast cannot remove this shortfall. The $C=2$ relaxed history has fraction 0.40733 just before opening and closing density ratio 0.93769. These limits also allow full power inside the window whether or not such channels could supply it.

If those ideal currents instead share an effective temperature $T_c$ distinct from $T$, the product ratio is $2T/T_c$. Reaching the target would require the essential infimum of $T_c/T$ on emitting rays to be at most about 0.48333 under these assumptions. Merely making the beam colder reduces its power per channel. For a fixed number $N$ of independent channels per proper area, the single-channel current inequality and Cauchy–Schwarz give $j_S^2\le N\pi k_B^2 J/(3\hbar)$. Thus $\Gamma=T_*\sqrt{N\pi k_B^2/(3\hbar J_*)}$ at exponent $1/2$ is an upper allowance in consistent physical units. No conversion from the dimensionless shell to a physical mode count is specified.

### A necessary current for the target

For the mean ratio 1.05682426, [the material bound](material.md) requires a pre-opening deficit $2V\ge D_{\min}\simeq0.03957851$ at some point. Write $v$ for elapsed source time from return to that point and $q=\int J\,du$ over this interval. Integrated entropy balance and concavity of $J^\nu$ give
$$
 2\Sigma_*\left[1-\sqrt{1-(q+D_{\min}/2)/\Sigma_*}\right]
 \le T_*(S_*-S)\le T_*\int j_S\,du
 \le \Gamma (J_*v)^{1-\nu} q^\nu .
$$
Both $v$ and $q$ are bounded above by the uninterrupted reference at opening. This follows from $du/dt=bk$ and the ordered depletion variables in the spherical comparison. Numerically $v\le v_F\simeq0.14509059$ and $q\le q_F\simeq0.02401457$. Use $v_F$ in the inequality and minimize the lower bound on $\Gamma$ over $0<q\le q_F$. Writing $w=D_{\min}/(2\Sigma_*)$, the unconstrained minimizer follows by differentiating,
$$
 r=\frac{1-w}{\nu+\sqrt{\nu^2-(2\nu-1)(1-w)}},\qquad
 q_0=2\nu\Sigma_*r(1-r).
$$
Indeed $r=\sqrt{1-w-q_0/\Sigma_*}$ solves $(2\nu-1)r^2-2\nu r+1-w=0$, strictly decreasing in $r$ on the physical interval. The ratio decreases from infinity at zero loss and increases immediately before the square root vanishes. Use $\min(q_0,q_F)$.

| Exponent | Minimizing loss | Necessary $\Gamma$ estimate |
|---|---:|---:|
| 1/2 | 0.015979 | 1.94624 |
| 4/5 | 0.024015 | 2.04489 |

These are relaxed necessary estimates, with the clock and deficit thresholds evaluated numerically. The optimization treats loss and available time separately and discards the detailed pressure history. Satisfying this test does not establish that the emission history exists. A decisive follow-up would derive the channel count, spectrum, entropy flux and radial stress from the same material and field dynamics.

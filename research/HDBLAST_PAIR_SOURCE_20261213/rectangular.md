# Separate limits for the long and short impulses

**The same two-wave conclusion holds at smaller momentum cutoffs.** A long-mode excursion and a short-mode excursion leave their strongest guaranteed signals at different positions. This permits a separate trial limit for each impulse. Use the hypotheses of [the two-wave argument](cone.md), with the canonical momentum radius $K$ now allowed anywhere from the listed $K_0$ to $2.5\times10^{10}$. Write $c=K/K_0\ge1$.

| Profile placement | $K_0$ | Upper density $r$ through $t=.002$ | Trial $R$ for mode 12 at $c=1$ | Trial $J$ for mode 3 at $c=1$ |
|---|---:|---:|---:|---:|
| Either | $10^8$ | $8.3\times10^{-19}c^2$ | 25,000,000 | 5,200,000 |
| Disjoint maxima | $4\times10^6$ | $1.33\times10^{-21}c^2$ | 1,000,000 | 100,000 |

For example, at $K=10^8$ either placement has $r<8.3\times10^{-19}$. The scalar velocity and final position enclosures of [the shell proof](scattering.md) follow. At larger cutoffs where both arguments apply, take the smaller density limit. This result assumes a continuous distribution of positions and momenta with the specified finite subtraction and current.

## Work up to the first exit

Stop if $|A_{12}|=cR$ or $|A_3|=cJ$. The quadratic part of the work primitive lies in $[0,c^2(5.65\times10^{-9})(R^2+J^2/4)/2]$. Use $\mu q/\pi<.028$ in the ball mass estimate. The budget of [Section 5](scattering.md) now gives
$$
 Q_{\max}\le c^2 B+c\,10^{-4}(.028)K_0\sqrt{Q_{\max}},\quad
 B=5.01\times10^{-36}+1.98\left[
  2X_0(R+J)+\frac{5.65\times10^{-9}}2(R^2+J^2/4)\right].
$$
The upper root for $Q_{\max}/c^2$ is below 4,130,000 in the first row and 6,600 in the second. Each density limit follows if the corresponding first exit is impossible.

## Cost on a selected set of positions

Use $\delta=.003$ in the matrix scattering estimate in [cone.md](cone.md). Choose a fixed local longitudinal axis at each selected point and orient its sign by the terminal longitudinal projection. Let $L$ be the absolute value of that projection. Write $B_\perp$ for a pointwise upper bound on the magnitude of the transverse impulse **at every earlier time and at the endpoint**. On a subregion of volume fraction $f$ let $\mathbb E$ be the conditional mean and use
$$
 \gamma^2\le\mathbb E L^2,\qquad b^2\ge\sup B_\perp^2,\qquad
 m_2\ge(\mathbb E B_\perp^4)^{1/2}.
$$
The spatial Cauchy–Schwarz step only uses $\mathbb E[L B_\perp^2]\le(\mathbb E L^2)^{1/2}m_2$. Thus with $s_0=(1-2\delta)\gamma$, $T_*=906000$ and transverse test radius $U$,
$$
 D\ge f(\sqrt G-\sqrt{\mathcal E})_+^2,\quad
 G=\frac{q^2\gamma s_0^2}{2\pi^3\mathrm e T_*}
 e^{-\pi T_*(\mu^2+m_2)/s_0}
 (1-e^{-\pi T_*U^2/s_0}),\qquad
 \mathcal E=\frac{q^2U^2[\mu^2+(U+b)^2]}{4\pi^2\delta}.
$$
Reducing $\gamma$ is safe before integration over the transverse disk because the radial integrand in the gain is increasing in $\gamma$. The retained longitudinal interval fits the ball whenever $(\sqrt{11}cR+\sqrt2 cJ)^2+U^2<K^2$.

## Base-scale tests

First let $c=1$. The radial coordinate $t_h$ and the relative angle $\chi$ are uniform independently. The profile lengths are $l=\sqrt{2t_h}$ or $\sqrt{2(1-t_h)}$ for mode 3 and $\beta=\sqrt{11}\,t_h^5$ for mode 12. In both tests the conditional mean of the longitudinal cross term vanishes by angle symmetry.

* **Long mode hits.** Use the local mode 3 axis, all angles and $0\le t_h\le h$. Here $f=h$, $\gamma^2=h J^2$ works for either placement, and $(2-h)J^2$ works for disjoint maxima. The transverse impulse is bounded by $B_\perp=\beta R|\sin\chi|$. Thus $b^2=11R^2h^{10}$ and $m_2=b^2/\sqrt{56}$ since the averages of $(t_h/h)^{20}$ and $\sin^4\chi$ are $1/21$ and $3/8$.
* **Short mode hits.** Use the local mode 12 axis at $z\le t_h\le1$ with angles within $a$ of 0 or $\pi$ modulo $2\pi$. Then $f=(1-z)2a/\pi$ and $\gamma^2=R^2(1-z^{11})/(1-z)$. Use $B_\perp=lJ|\sin\chi|$, so $b^2=2J^2a^2$ for either placement or $2(1-z)J^2a^2$ for disjoint maxima. Use $m_2=b^2/\sqrt5$ by the fourth moment of the angular distance.

| Placement | $h$ | $z$ | $a$ in radians | $U$ long | $U$ short | Long cost exceeds | Short cost exceeds |
|---|---:|---:|---:|---:|---:|---:|---:|
| Either | .025 | .85 | $6.5\times10^{-7}$ | 1.2 | 10.5 | 4,530,000 | 4,530,000 |
| Disjoint | .035 | .90 | $2\times10^{-5}$ | .5 | 2.2 | 9,810 | 8,350 |

Both costs exceed the full budget in each row. [The arithmetic checker](rectangular.py) verifies these comparisons with rational bounds.

## Extending the comparison to larger radii

For the **long** test take $h\mapsto h c^{-1/9}$, $\gamma\mapsto\gamma c^{17/18}$ and $U\mapsto U c^{17/36}$. The new $\gamma$ is a lower bound in either placement since the disjoint factor $2-h$ only increases. The quantities $b^2$ and $m_2$ scale by $c^{8/9}$, so $(\mu^2+m_2)/s_0$ does not increase. Thus $G$ grows at least as $c^{17/6}$, $\mathcal E$ at most as $c^{17/9}$, and $f$ decreases by $c^{-1/9}$. The lower cost grows at least as $c^{49/18}$.

For the **short** test keep $z$ fixed and take $a\mapsto a c^{-1/2}$, $\gamma\mapsto c\gamma$ and $U\mapsto U c^{1/2}$. Now $b^2$ and $m_2$ scale by $c$. The gain grows at least as $c^3$, the error at most as $c^2$ and the retained volume scales by $c^{-1/2}$. The lower cost grows at least as $c^{5/2}$.

The cylinders still fit because $U$ grows at most linearly. Both cost bounds grow faster than the budget, excluding every proposed hit. The density remains below the shell bootstrap cap even at the largest allowed $K$. This is a uniform estimate across a range of finite regulators. It provides no regulator-independent limit.

    python -I -B rectangular.py

# How much integrated current can the growing waves tolerate?

The calculation below is conditional on a bound for the time integral of the current. It converts that bound to **a required first crossing** for every split of the seed energy between the two waves, including a split of 0.1% to the shorter wave. It permits the instantaneous current to change sign or to rotate the wave vector. No positivity of the work of the charges is assumed.

Use the finite two-wave model, clock, contact data and incident histories in the [early history proof](../HDBLAST_AFTER_CONTACT_20261213/history.md). Let $x,y$ be magnetic and electric coefficient vectors, $|x_0|^2=10^{-35}$, $y_0=0$, $c=\operatorname{diag}(c_3,c_{12})$ with $c_n=n/(a_0\lambda)$, and $g=B\alpha u/\lambda$. Thus $c_{12}=4c_3\in(5.63,5.65)\times10^{-9}$. With a constant $D_0=1-Z_E\in[.96,1]$ and the **unmodified** projected current $\mathcal J$, define
$$
 x'=cy,\quad D_0 y=Z-d,\quad Z=\int_0^\eta gx\,ds,\quad
 d=\int_0^\eta(cx+\mathcal J)\,ds,\qquad
 W=\int_0^\eta|g||x|\,ds .
$$
Here $Z$ is a vector, distinct from the scalar subtraction coefficient $Z_E$. The variable $W$ measures the accumulated magnitude of the driving term. It has the units of the electric coefficient. It does not measure energy or heat.

Suppose from $\eta_0=20000$ through the first hit of a target $W$ or the indicated deadline, whichever is earlier,
$$
 \left|\int_0^\eta\mathcal J\,ds\right|\le .30W+10^{-19}.
 \tag{1}
$$
Then the hit must occur no later than the corresponding deadline in conformal time.

| Target $W$ | Any initial magnetic vector of the stated norm | Entire seed in harmonic 12 |
|---:|---:|---:|
| $10^{-9}$ | 412000 | 253000 |
| $10^{-8}$ | 479000 | 285000 |
| $10^{-7}$ | 547000 | 316000 |

On this interval $|y|>.3889W$ for every seed and $|y_{12}|>.651W$ for the pure short seed. Each row requires the current estimate through its **own** stopping point. These times are conservative limits, with no claim about the timing of a peak or a reversal. The [integer and rational checks](onset.py) evaluate the scalar enclosures and the bounds below.

## 1. Common time bounds

The [finite shell proof](../HDBLAST_INITIAL_STATE_20261213/logshell.md) supplies $.9999<\alpha\le1$ and encloses the scalar acceleration by the [archived knot calculation](../HDBLAST_PAIR_SOURCE_20261213/previous/excursion.py). The proper time at $\eta=550000$ is at most $550000/\lambda<.002$. The checker repeats the scalar enclosure on every incident segment it needs, using the original input bytes and the same allowance of $.02$ for the terms omitted from the scalar acceleration. A proper-time segment contained in $[l,r]$ can meet only conformal bins intersecting $[\lambda_{\min}l,\lambda_{\max}r/.9999]$. The checker includes every such segment in each bin of length 1000. Values exactly at endpoints are covered by continuity. It takes the smallest lower and largest upper bound for $g$ over all contributing segments. With $G(\eta)=\max_{\eta_0\le s\le\eta}g(s)$, this yields
$$
 .069<g\le G<1.931,\qquad g>.75 G\quad (\eta_0\le\eta\le550000),\qquad
 g>1.35\quad (300000\le\eta\le550000).
$$
In particular no assumption that $g$ increases monotonically is needed.

For the mass calculation the same segments give a bound on $|\dot H|$ from $.14+j_{\rm in}^2+(j_{\rm in}-b_s u)^2$ in proper time, by the earlier shell bounds. Its upper envelope is below $23.255$. For conformal integrals use $m''=\mu\alpha^3(\dot H+2H^2)/\lambda^2$ with $|H|<.03$. Integrate the piecewise constant majorant on each bin starting at contact. With $I$ denoting integration from zero in conformal time the resulting upper bounds are

| $\eta$ | $I\lvert m''\rvert$ | $I^2\lvert m''\rvert$ | $I^3\lvert m''\rvert$ |
|---:|---:|---:|---:|
| 450000 | $8.01\times10^{-12}$ | $1.69\times10^{-6}$ | $.222$ |
| 500000 | $8.27\times10^{-12}$ | $2.10\times10^{-6}$ | $.316$ |
| 550000 | $8.45\times10^{-12}$ | $2.52\times10^{-6}$ | $.431$ |

## 2. The initial cone

The [early estimate](../HDBLAST_AFTER_CONTACT_20261213/history.md) gives $|y'|<6\times10^{-19}$, $\int_0^{\eta_0}g>500$, $\int_0^{\eta_0}|g|<851$ and $g>-3\times10^{-8}$ on the initial interval. Hence
$$
 |x-x_0|\le c_{12}\eta_0^2(6\times10^{-19})/2,\qquad
 \int_0^{\eta_0}\max(-g,0)\,ds\le .0006 .
$$
All $x$ on that interval and $Z(\eta_0)/\int_0^{\eta_0}g$ lie within $.215|x_0|$ of $x_0$. For the second claim multiply the drift bound by at most $1+.0012/500$. Their angles to $x_0$ are thus at most $\arcsin(.215)$. Write
$$
 X=|Z|,\quad z=Z/X,\quad U=z\cdot x .
$$
At $\eta_0$, $X>1.23\times10^{-15}$, $U>2.2\times10^{-18}$ and $|x|<1.45U$, using the mutual cosine bound $1-2(.215)^2$. Also $W<1.05\,\hat x_0\cdot Z$ there, where $\hat x_0=x_0/|x_0|$. Indeed $|x|\le\hat x_0\cdot x/.976$, and replacing $g$ by $|g|$ in this projection costs at most $.0012(3.85\times10^{-18})$ before dividing by $.976$.

The restoring term from the initial interval contributes at most $4.36\times10^{-22}$ in norm, and $c_{12}/g<10^{-7}$ thereafter. We can use
$$
 \int_0^\eta|cx|\,ds\le10^{-21}+10^{-7}W,\qquad
 |d|\le .3000001 W+1.01\times10^{-19}.
 \tag{2}
$$

## 3. A bound on how far the vectors can turn

Set $M=1.45$, $\rho=.436$, $a=.562$. Until a first equality $|x|=MU$ we have $X'=gU>0$, $W'=g|x|\le M X'$ and $W\le M X$. By (2), $|d|<\rho X$. In particular $X$ stays away from zero, and $U$ is positive as shown by the next inequality. With $C=c/c_3=\operatorname{diag}(1,4)$,
$$
 U'=g\frac{|x|^2-U^2}{X}+\frac{c_3 X}{D_0} z\cdot C(z-d/X)
 \ge g\frac{|x|^2-U^2}{X}+\frac{a c_3 X}{D_0}.
 \tag{3}
$$
Indeed for $s=z\cdot Cz\in[1,4]$ the last scalar product is at least $s-\rho\sqrt{5s-4}\ge .8-1.25\rho^2>a$, because $C^2=5C-4I$.

Put $R=U/X$. Since $R'\ge a c_3/D_0-gR^2$,
$$
 R\ge\sqrt{a c_3/(D_0 G)}.
 \tag{4}
$$
The initial bound follows from $G\ge.069$ and $X(\eta_0)<851(3.85\times10^{-18})$. For each fixed endpoint replace $g$ by its maximum from $\eta_0$ to that endpoint in the scalar differential inequality. Comparison with the constant equilibrium gives (4), without differentiating $G$.

To exclude the proposed first equality, at the boundary set $n=x/|x|$, $k=\sqrt{M^2-1}=1.05$, $v=(n-Mz)/k$. Then $|v|=1$ and $v\cdot z=-k/M$. We have
$$
 (|x|-MU)' =
 \frac{k c_3 X}{D_0}v\cdot C(z-d/X)
 -M g k^2 R^2 X .
$$
Write $s=v\cdot Cv$. The component of $Cv$ perpendicular to $v$ has norm $\sqrt{(s-1)(4-s)}$, and the component of $z$ perpendicular to $v$ has norm $1/M$. Therefore
$$
 v\cdot C(z-d/X)
 \le-\frac{k}{M}s+\frac{\sqrt{(s-1)(4-s)}}{M}+\rho\sqrt{5s-4}<.631 .
$$
Use the tangent majorants $(s+2)/(2\sqrt2)$ and $(5s+2)/(2\sqrt6)$ at $s=2$ for the two square roots. The resulting affine upper bound is checked at $s=1,4$. By (4) the subtracted term after division by $k c_3 X/D_0$ is at least $.75 M k a>.631$. The derivative at the boundary would be strictly negative. This excludes first contact from below, closing the cone.

## 4. Growth and impulse

We now have
$$
 |y|\ge(1-\rho)X>.3889W,\qquad |y|<1.36W,\qquad
 \frac{W'}W\ge\frac{gR}{M}\ge\frac{\sqrt{.75\,a c_3 g}}M .
$$
The upper field bound follows from $X\le W$ and (2). The last expression exceeds $4.4\times10^{-6}$ from $\eta_0$ onward and $1.94\times10^{-5}$ after $\eta=300000$. For example $\int_{\eta_0}^\eta W^2\,ds<125000 W(\eta)^2$. The interval before $\eta_0$ costs at most $20000 W(\eta_0)^2$.

Equation (4) and $G<1.931$ give $|x|\ge U>1.395\times10^{-5}W$. Thus
$$
 \frac12 x\cdot c^{-1}x>.0172 W^2,\qquad
 \left|\int_0^\eta y\,ds\right|=|c^{-1}(x-x_0)|
 \ge\frac{|x|-|x_0|}{c_{12}} .
$$
At $W=10^{-7}$ the impulse exceeds $.0002469$ and the weighted magnetic quantity exceeds $1.72\times10^{-16}$. The latter comes from integrating $x\cdot y$ and differs from the ordinary magnetic energy $|x|^2/2$. At $W=10^{-8}$ the impulse exceeds $.00002468$.

## 5. A tighter comparison when the seed is entirely in harmonic 12

Choose the sign of the short-wave coordinate so $x_{12}(0)>0$. At $\eta_0$, $x_{12}>2.4\times10^{-18}$, $Z_{12}>1.23\times10^{-15}$, $|x_3|<.3 x_{12}$, $|Z_3|<.3 Z_{12}$ and $W<1.05 Z_{12}$ by Section 2. While the magnetic inequality holds, $Z_{12}'=g x_{12}$, $|Z_3'|\le.3 Z_{12}'$ and $W'\le1.05Z_{12}'$. Consequently $|d|<.316 Z_{12}$ by (2), $y_{12}\ge.684 Z_{12}>.651W$ and
$$
 |x_3'|\le \frac{c_3}{D_0}(.3+.316)Z_{12}
 <.3\frac{c_{12}}{D_0}(.684)Z_{12}\le.3 x_{12}' .
$$
The inequality persists by integration and the short components stay positive.

## 6. Obtaining the deadlines

For arbitrary seeds compare the positive pair $(U,X)$ on each bin with the constant matrix
$$
 A=\begin{pmatrix}0&a c_{\min}\\g_{\rm lower}&0\end{pmatrix},
 \qquad c_{\min}=5.63\times10^{-9}/4 .
$$
Here $g_{\rm lower}$ is the lower bound for that bin. Equations (3) and $X'=gU$ imply the componentwise derivative inequality. In the short case take $(x_{12},Z_{12})$ with upper-right entry $.684(4c_{\min})$. Both matrices have nonnegative entries. The exact lower propagator over $h=1000$ is bounded below entrywise by $I+hA+(hA)^2/2+(hA)^3/6$. The checker iterates this polynomial on lower initial values, rounding each output down to a multiple of $10^{-40}$. At each listed deadline the lower second coordinate exceeds the target for all four input files. Since $W\ge X\ge Z_{12}$ and $W$ is continuous, assuming no earlier hit gives a contradiction.

# A heat budget that allows repeated reflections

[Overview](README.md) · [Which rays can return?](focusing.md) · [Directional filters](channels.md) · [Exact comparisons](retention.py) · [Table](retention.csv)

**For one fully open thermal channel with angle-independent transmission, less than 0.98% of the starting comoving radiation energy remains by the cut.** This conclusion allows the emitted particles to gravitate, return and be absorbed or reflected repeatedly. It is conditional on the transport and gravity model below. The first step is to bound the total push of the returning radiation. Bounding its heat alone would leave the expansion undetermined.

## What is assumed?

Use the [earlier local equations](../HDBLAST_RESERVOIR_20270101/feedback.md) on a reflection-symmetric expanding wall with tuned tension. Lengths and times use the bulk curvature length $L$, with $c=1$. Use the sphere $k=1$ or the plane $k=0$. Assume the regularity, chart, nonnegative mass and stress conditions of [the ray argument](focusing.md). There is no incoming population at opening, later external illumination, independent coherent signal, interior scattering or reflection off any other surface. The outgoing thermal flux is incoherent. A contact splits a ray between immediate absorption into the bath and elastic specular reflection in the wall frame, with nonnegative fractions summing to one. Absorbed energy can contribute to fresh thermal emission. There is no independent storage or work at the contact. All bulk pressure at the wall comes from these fluxes.

The free choice of split gives a conservative bound. In a reciprocal grey channel absorption would equal the emissivity, including full absorption at unit transmission. The calculation includes that case without assuming that every independent choice is realizable.

These are bounds on regular solutions over the interval to the first $H_c=.01$ crossing, with continuous wall variables and integrable fluxes. The estimates apply to each earlier interval as well. They give no existence theorem for the Einstein equations coupled to a kinetic distribution and a moving wall. In particular, a singularity, a caustic invalidating the assumed chart, or a new boundary condition would require separate analysis.

Let $s=R/R_a$, $y=s^2H$, $z^2=k/R^2$, $S=1+\rho$ and $U=m/R^4$. Use $D_g$ for the quantity called $W$ in the ray argument. Start at $s=1$ with $R_a>10^{26}$ and use the following inclusive input boxes, subject to the constraint.

| Quantity | Lower | Upper |
|---|---:|---:|
| $H_a$ | .12886025 | .12886034 |
| Bath energy density $r_a$ | .00826830 | .00826831 |
| Temperature $\Theta_a=T_aL$ | 399 | 399.5 |
| $B=\beta\Theta_a$ | .1901646 | .1901648 |
| Remaining field and spring energy $e_a$ | 0 | $1.01\times10^{-11}$ |

Here $\beta=15\zeta(5)/(\pi^5g_\rho)$ and $g_\rho=106.75$ is constant. [Opening check](opening.py) numerically connects the boxes to time 228 of the one-spring trajectory with $\tau=.00343$, $X=2$ and [earlier calibration](../HDBLAST_STATE_TEST_20270101/state.csv) $\ell=4244281.461733577$. The boxes are hypotheses for the bounds. The two numerical evolutions do not certify the early trajectory or its calibration.

Define $W=s^4r/r_a$ and the cumulative emitted energy $Q$, recovered heat $I$ and residual heating $K$ by integrating the respective positive rates times $s^4\,dt/r_a$. For example $dQ=s^4J_{\rm em}\,dt/r_a$. Then

$$
 W=1-Q+I+K,\qquad \Theta=TL=\Theta_a W^{1/4}/s .
$$

## A bound on all contacts

Temporarily take $.123\le y\le.129$ and $H\ge H_c$. These bounds are checked below. A ray with inward launch cosine $a$ can return only if

$$
 a\le c(s)=.129/s^2-.034045/s\le .094955 .
$$

At each visit its outward cosine $b$ is below $.11810$. The conserved tangential momentum magnitude $l=R E_{\rm wall}\sqrt{1-b^2}$ is also unchanged by the reflection. The ratio of comoving energies on any visit to that at launch is therefore $\sqrt{1-a^2}/\sqrt{1-b^2}<1.0072$. Absorbed fractions of the original ray weight sum to at most one. The same factor bounds the *total* heat per eligible ray, even if there are infinitely many partial reflections. For angle-independent transmission, integrating the sharper ratio over $3a\sqrt{1-a^2}\,da$ as in [focusing](focusing.md) gives

$$
 I\le\int d(s)\,dQ,\qquad d(s)=\min\{.01356,\ 1.511\,c(s)^2\}.
$$

Pressure requires a different sum. At a visit the incident and reflected momenta add. Even a perfect mirror deposits momentum. Split the ray into histories ending at absorption or continuing through the last counted visit. A contact costs at most $2b\sqrt{1-a^2}/\sqrt{1-b^2}$ in comoving normal impulse per launch energy. Put $w=(dR/d\lambda)/l$ for affine parameter $\lambda$ and $D_g=\sqrt{w^2+k/R^2}$. Between successive visits $D_g$ cannot increase. Across each reflection followed by another visit,

$$
 w_{\rm in}-w_{\rm out}=2Sb/\sqrt{1-b^2},\qquad
 D_{g,\rm in}-D_{g,\rm out}\ge b/\sqrt{1-b^2}.
$$

Indeed $w_{\rm out}>0$ with $w_{\rm out}^2\ge H_c^2-10^{-52}$ since the next leg returns. Thus $\partial_w D_g\ge1/2$ across this jump. At the **last** counted contact we use $D_{g,\rm in}-H_c\ge b/\sqrt{1-b^2}$ directly, allowing either sign of the outgoing derivative. The sum telescopes, even for an arbitrary finite prefix of an infinite sequence. The total is at most

$$
 2\sqrt{1-a^2}(D_{g,e}-H_c)
 \le 2\left[.129-a+10^{-26}-.01\sqrt{1-a^2}\right].
$$

It is below $.2381$ uniformly, and below $2(.1191-a)$ on $[0,.095]$. The first bound uses that the expression in brackets decreases over this cone. For the grey channel, integrating the second bound against $3a\,da$ up to $.095$ gives less than $.00162$. Nonnegative sums extend these bounds to the limit. Thus for total positive normal pressure $P$ including emission,

$$
 \int s^4P\,dt/r_a \le (3\pi/16+.00162)Q .
$$

This uses comoving particle number per unit coordinate area between hits, or equivalently spatial homogeneity and particle conservation. In particular an arrival-time compression can increase instantaneous pressure without violating the integrated estimate.

## Closing the expansion bounds

Keep the old residual $e=v^2/2+V+\tau F^2/(2\gamma)$, with $V\ge0$, $\rho=r+e$, and $\dot e=-3Hv^2-\dot K r_a/s^4$ where $\dot K r_a/s^4=F^2/\gamma+\Gamma v^2\ge0$. The [constraint and acceleration](../HDBLAST_RESERVOIR_20270101/feedback.md) give

$$
 H^2+z^2=\rho(2+\rho)+U,\qquad
 \dot y=-s^2[z^2+2\rho^2+(1+\rho)(3v^2-4e)+P].
$$

Write $r_0,r_1,h_0,h_1,B_0,B_1$ for the box endpoints and $\sigma$ for the upper limit on $e_a$. Throughout the provisional interval, $s\le\sqrt{12.9}<A=3.592$, $dt=s\,ds/y$, and the elapsed time is below 49. Hence $K\le A^4\sigma/r_0<K_*=2.1\times10^{-7}$. With $\delta=.01356$ we obtain

$$
 W\le1+K_*,\quad Q\le (1+K_*)/(1-\delta),\quad
 s^4\rho\le \rho_* =r_1(1+10^{-6}).
$$

The curvature and residual terms together change $y$ by less than $\eta=3\times10^{-8}$ since $|3v^2-4e|\le4e$. Integrating $2s^2\rho^2$ gives at most $\rho_*^2/(2\cdot.123)$. Using $s^2\le s^4$ in the pressure integral,

$$
 .123<h_0-\eta-\rho_*^2/(2\cdot.123)-r_1(.58905+.00162)Q
 \le y\le h_1+\eta<.129 .
$$

Both inequalities are strict at the provisional limits, so the first exit cannot be through either limit. Continued regular expansion must reach the cut within the stated time.

## Resolving a narrow interval in transmission

One grey continuum with constant $\epsilon$ has $J_{\rm em}=4\epsilon\beta\Theta r$. Thus $dQ/ds=4B\epsilon W^{5/4}/y$. With the same realized $y(s)$, let

$$
 L_0(s)=\left(1+B\epsilon\int_1^s du/y(u)\right)^{-4}.
$$

Comparison for the increasing loss function $W^{5/4}$ gives $L_0\le W\le L_0+I+K$. For an entire interval $\epsilon_-\le\epsilon\le\epsilon_+$ set

$$
 L_*(s)=[1+B_1\epsilon_+(s-1)/.123]^{-4},\qquad
 \bar Q(s)=(1+K_*-L_*(s))/(1-\delta).
$$

Then $Q(s)\le\bar Q(s)$, also if frozen after the cut. Put

$$
 m_*=h_0-\eta-\rho_*^2/(2\cdot.123)-r_1(.58905+.00162)\bar Q(A),\quad
 h=h_1+\eta,\quad D=r_0^2 L_*(A)^2/(2\cdot.129).
$$

Integrating $2s^2r^2$ with $W\ge L_*(A)$ gives $m_*\le y\le h-D(1-s^{-4})$. Hence

$$
 s_0=\sqrt{m_*/H_c}\le s_c\le s_1=\sqrt{[h-D(1-s_0^{-4})]/H_c},
$$

$$
 \frac{s_0-1}{h}+\frac{D}{h^2}\left(s_0-1-\frac{1-s_0^{-3}}{3}\right)
 \le \int_1^{s_c}\frac{ds}{y}\le\frac{s_1-1}{m_*}.
$$

For $I$, divide $[1,A]$ into 256 equal intervals. Weight each increment of $\bar Q$ by $d$ at the left endpoint, taking the initial cumulative value as zero. This is an upper bound by summation by parts because $d$ decreases. Individual increments need not dominate the true ones. Substitute the integral and heat bounds into the comparison for $W$. All columns in the [table](retention.csv) refer to the cut, including the limits on $y$. The table also encloses $U/(H_c^2+z_c^2)$ using the density and radius intervals. This fraction is a term in the gravitational constraint. It has no direct interpretation as a measured abundance of extra particle species.

[The program](retention.py) uses rational arithmetic, integer square roots and outward rounding. It checks $[0,.000657]$ on the retaining side and $[.000660,.0008]$, $[.0008,.01]$, $[.01,1]$ on the losing side. The first interval even exceeds $.99(1+K_*)$. The open gap is unresolved. There is no assumed monotonicity of the coupled evolution in $\epsilon$.

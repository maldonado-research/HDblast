# How the first returning tide enters the core

A returning slope of the null tidal field passes through the emitter with unit leading coefficient in the common material frame. Its effect on the emitted power starts at **fifth order in elapsed time**. The deposited energy and pressure of the outer wall do not appear as a second incident dust stream. The calculation below follows curvature, the junction conditions and the surface conservation laws independently of a metric evolution.

## Comparison and input

Take the [stiff emitter](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) at $e=9/5$ with normal outgoing dust, initially quiet vacuum core, and the unperturbed spherical discharge. Work at linear order in one real scalar harmonic $Y$, $\ell\ge 2$. Compare the actual solution with a fictitious smooth continuation of the pre-return solution without the receiver signal. This is a local subtraction with the same spherical background and identical source and core histories through first return. No physical wall is required to realize the comparison solution. **Except for background quantities, symbols below denote differences of the linear coefficients**, actual minus comparison.

Let $u_*$ be the background proper time of first return at the emitter, $t=u-u_*$ the time since then, and $T_j(t)=t^j/j!$. We use positive $t$ and smooth one-sided traces. Assume the [regular bulk fronts](../HDBLAST_RECEIVER_TIDES_20261219/reflection.md), a continuous material state and second forms at the encounter, no impulses and no additional sources on the transmitted characteristics. The new inward wave in the core is measured relative to a core that can already be carrying gravitational waves from the original launch. Only the **difference** has zero earlier data.

Write $U$ for the source fluid velocity, $n$ for the normal from core to gap, $k=U+n$ and $l=U-n$ at emission. Use $w,z,y$ for the respective coefficients of the trace-free parts of $R_{k i k j}, R_{l i l j}, R_{l i k j}$ on $(D_iD_jY)^{\rm TF}$. Subscripts $g,c$ denote gap and core. We use the incoming data
$$
 w_g=\mathcal I T_1+O(t^2).
$$
For the [perfectly absorbing receiver with identical sides](../HDBLAST_RECEIVER_TIDES_20261219/reflection.md), $u_*=0.50490940702548\ldots$ and $\mathcal I=-0.02588739145\ldots$ per unit initial drive. The sign uses receiver side minus source side across the returning characteristic. More generally the derivation takes $\mathcal I$ as input.

Why use this slope at the emitting surface? In the affine gap chart the tangent on the source is $\partial_u=\mathcal D+k/2$ with $\mathcal D=l/2$ on the background. The value of $w_g$ is continuous across the returning characteristic and its tangential derivative difference there vanishes. The incident projected derivative difference is therefore half the difference in $k w_g$. At the new **outgoing** characteristic launched from this encounter, $w_g$ is a tangential curvature component. Its value and $k$ derivative pass across by tangential matching. The [gap transport equation](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) for $l w_g$ involves only $w_g$, two further tangential curvature components and the beam shear. These also agree at the cut by the common connection and tangential curvature. Thus the response does not reset the incident slope. Evaluating a first-order tidal perturbation at a time shifted by a first-order amount does not change this linear result.

## Core boundary and outgoing tide

Put
$$
 A=\sqrt{1+e^2},\quad a=e/A,\quad c=A/e,\quad d=c-a,\quad
 \lambda=\ell(\ell+2)/e^2,\quad D=\lambda-3/e^2,\quad
 g=3c-a,\quad j=g-8\Sigma .
$$
Here $\Sigma$ is the background surface density, $\dot\Sigma=-j\Sigma$, and $S=\Sigma(u_*)$. Write $K,Z$ for the trace-free inner spatial extrinsic curvature and material shear potentials. Gauss and Codazzi give the two [null jumps](../HDBLAST_TIDAL_BENDING_20261219/extension.md)
$$
 w_g-w_c=\Sigma(18K+24Z),\qquad z_g-z_c=\Sigma(18K-24Z).
$$
The common induced curvature drops out of the differences, so these jumps allow a perturbed vacuum interior.

Use the [core projections](../HDBLAST_UNEVEN_LAUNCH_20261219/core.md) $E,M,P$ of $C_{nUnU}, C_{UnUi}, C_{nUni}$ on $Y,D_iY,D_iY$. With $m=M-P$, $p=M+P$,
$$
 \begin{aligned}
 \dot m &=D w_c/3-E/2-(5c-4a)m/4-cp/4, & \dot E&=\lambda(m-p)/2,\\
 y_c&=(E+3cM)/(2D),&
 z_c&=\frac{3}{2D}\big[E+(3c-2a)M+2dP-2\dot p\big].
 \end{aligned}
$$
The other boundary relation follows from the vacuum wave equation for $H=(r/e)^{7/2}E(t,r)$ with optical position $x=A(\arctan r-\arctan e)\le0$ and static time scaled to source proper time. With the same potential $\mathcal V(x)$ as in the [core calculation](../HDBLAST_UNEVEN_LAUNCH_20261219/core.md),
$$
 \lambda p=cE/2+\int_0^t\mathcal V(s-t)H(s,s-t)\,ds .
$$
No reflection from the center can affect these first terms. The integral is $O(t\sup_{s\le t}|E(s)|)$ locally. In particular setting $p=0$ identically would lose a cancellation in $z_c$.

In the [intrinsic surface notation](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md), let $\kappa$ be the change in the spatial trace of the inner second form, $b_K$ its mixed potential, and $\theta$ the expansion. The scalar constraints give
$$
 K=-(\kappa+3M/2)/D,\qquad
 Z=-(\theta+3c b_K-3P/2)/D.
$$
All differences vanish at the encounter. In particular $w_c(0)=0$ by the jump. The boundary equations give $\dot m(0)=\dot E(0)=\dot p(0)=0$ and the first surface derivatives vanish. Thus $K,Z=O(t^2)$, so $w_c$ and $w_g$ have the same slope. Define
$$
 C=\lambda D\,\mathcal I/6 .
$$
Successive integration gives
$$
 \begin{aligned}
 m&=(D\mathcal I/3)T_2+O(t^3),\qquad
 M=-P+O(t^3)=(D\mathcal I/6)T_2+O(t^3),\\
 E&=C T_3+O(t^4),\qquad
 p=c C T_3/(2\lambda)+O(t^4).
 \end{aligned}
$$
The surface equations below then give $b_K=O(t^3),\ \theta,\kappa=O(t^4)$ and
$$
 K=-\mathcal I T_2/4+O(t^3),\qquad Z=-\mathcal I T_2/4+O(t^3).
$$
Hence
$$
 \boxed{\quad
 w_c-w_g=\tfrac{21}{2} S\mathcal I T_2+O(t^3),\qquad
 z_g-z_c=\tfrac32 S\mathcal I T_2+O(t^3).\quad}
$$
The coefficient in the first equation is a **difference**. The incoming waveform can itself have a quadratic term.

To evaluate $z_c$, insert the equation for $p$ and use $\dot E=\lambda(m-p)/2$. The bracket in $z_c$ becomes
$$
 E+(3c-2a)p-\frac{2}{\lambda}\frac{d}{dt}
 \int_0^t\mathcal V(s-t)H(s,s-t)\,ds .
$$
The free wave near this corner is $E(t+x)$ with zero extension for negative arguments. The potential correction is $O(t^2\sup|E|)$ on the small triangle. The integral therefore starts with $\mathcal V(0) C T_4/2$ since its leading integrand is supported on $s\ge t/2$. With $\mathcal V(0)=\lambda+3/(4e^2)-1/4$ and smooth one-sided expansion we obtain
$$
 z_c=\tfrac{3}{16}c^2\mathcal I T_3+O(t^4),\qquad
 z_g=\tfrac32 S\mathcal I T_2+O(t^3).
$$
This separates the tide generated toward the gap from the later-order opposite projection in the core.

## Propagation into the vacuum

At fixed $0<r\le e$, let $\eta=t+x$ measure time since the transmitted front arrives in the scaled static coordinates. Before any central reflection the leading signal is
$$
 \boxed{\quad
 E(t,r)=(e/r)^{7/2} C T_3(\eta)+O(\eta^4),\qquad
 w_c(t,r)=\frac{1+e^2}{1+r^2}\sqrt{\frac r e}\,\mathcal I\eta+O(\eta^2).\quad}
$$
Here $k,l$ use the static orthonormal frame in the interior and the same harmonic convention at radius $r$. For the first formula, write the wave equation as $4H_{\eta\zeta}=-\mathcal V H$ with $\zeta=t-x$. The zero front value and the boundary data $H(\eta,\eta)=E(\eta)$ give the free term. The integrated potential term is bounded by a constant times $\eta\sup|H|$ for bounded $\zeta$ away from the center. It therefore first contributes at fourth order.

For the second formula the [vacuum curvature equation](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) gives $l w_c=(2a_r-c_r/2)w_c+O(\eta^2)$, where $a_r=r/\sqrt{1+r^2}$ and $c_r=1/a_r$. The other curvature components enter at second order because their $k$ equations integrate $w_c$ across the thin region behind the inward front. Since $l\eta=0$ and $lr=-\sqrt{1+r^2}$, the radial factor displayed above integrates this transport law. The formulas are not uniform as $r$ approaches zero. Neither expression describes passage through the center.

## Equal material ages and emitted power

Use $q$ for the projected density gradient potential, $\nu$ for the difference of the advected marker number density $N$ normalized to background one, and $y_i$ for marker fraction differences. Let $u_i>0$ denote rates, $h_i$ the gains, $F=\sum_i h_i y_i$ the **response** of the drive, and $H_1=\sum_i h_i u_i$. The [surface equations](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md) read
$$
 \begin{aligned}
 \dot b_K &=F-\kappa-dq/2+M, &
 \dot\kappa &=-\lambda b_K-d\theta,\\
 \dot\theta &=\lambda q/2+(3c+a)\kappa-3cF+E, &
 \dot q &=-2\theta+(8\Sigma+j/2)q-F,\\
 \dot\nu&=-\theta, &
 \dot y_i&=u_i(\nu/4-y_i).
 \end{aligned}
$$
The first contributions are
$$
 \begin{aligned}
 b_K&=D\mathcal I T_3/6+O(t^4),\quad
 \kappa=-C T_4+O(t^5),\quad \theta=C T_4+O(t^5),\\
 q&=-2C T_5+O(t^6),\qquad
 \nu=-C T_5+O(t^6),\qquad
 F=-H_1 C T_6/4+O(t^7).
 \end{aligned}
$$
The surface lapse on fluid-orthogonal cuts is $1-qY/2$ in the difference calculation. The difference $T$ in accumulated proper ages at fixed cut label obeys $\dot T=-q/2$, with $T(0)=0$. Hence $T=C T_6+O(t^7)$. Since $\dot{\log\Sigma}=-j$ on the background, the relative change of density at equal age is $q_{\rm age}=q+jT$. The marker background is constant. Consequently
$$
 \dot q_{\rm age}=-2\theta+8\Sigma q_{\rm age}-F,\qquad
 q_{\rm age}-2\nu=-16 S C T_6+O(t^7).
$$
The latter quantity is the change of $\log(\Sigma/N^2)$. It cancels the fifth-order compression term without needing the next incoming derivative.

With $\Delta$ explicit for physical quantities compared at equal age, the local emitted power per proper area per proper time is $J=\Sigma(g-8\Sigma+F_{\rm total})$. Thus
$$
 \boxed{\begin{aligned}
 \Delta\Sigma&=-2S C T_5+O(t^6),\\
 \Delta J&=\Sigma[(g-16\Sigma)q_{\rm age}+F]
           =-2 S(g-16S)C T_5+O(t^6),\\
 \Delta(J/N)&=-S(g-24S)C T_5+O(t^6).
 \end{aligned}}
$$
For the last line follow a fixed set of material markers. Their proper volume on the layer, also the area emitting into the bulk, changes fractionally by $-\nu$. This accounts for the term $-\Sigma j\nu$ added to $\Delta J$. The two power coefficients would vanish at different background densities. These algebraic cancellations do not imply that either density is realized at first return in the benchmark. No integrated luminosity excess follows at linear order since the harmonic has zero angular mean.

For a quadrupole per unit initial drive, $S=0.10278215185\ldots$ and $g=2.55771943754\ldots$. The fifth derivatives of $\Delta\Sigma,\Delta J,\Delta(J/N)$ are approximately $0.00337952,0.00308619,0.000153680$. For $H_1=1$ the sixth derivative of the marker response is $0.00411005$. These are **derivatives**. Powers of elapsed time include the factorials above. For this normalization and positive $Y$, compression increases the local power relative to the comparison history immediately after return. A fixed material patch retains only about five percent of that leading change after its area adjustment.

## Intrinsic curvature checks

The induced spatial scalar curvature on material cuts changes by $4c\kappa-2E=-2C T_3+O(t^4)$. Gauss gives the intrinsic electric Weyl coefficient
$$
 C^{(4)\rm TF}_{U i U j}=
 \frac{w_c+z_c+6 y_c}{8}+\frac{c-a}{2}K
 =\frac{\mathcal I}{8}t+O(t^2).
$$
Indeed the trace-free induced timelike tidal coefficient is $(w_c+z_c+2y_c)/4-aK$ and the spatial contraction is $y_c+cK$. Their half-sum is the electric Weyl coefficient. A curvature response can thus precede a change in emissivity by several orders in time. The result addresses a fixed mode of an idealized shell and does not establish a visible plasma or a cosmological observation.

[Exact coefficient checks](transmission.py) reproduce the orders and cancellations, including the two powers of time separating the tidal slope and the core radial electric scalar. Run with Python 3 and assertions enabled.

# From the regular core to the receiving wall

[Overview](README.md) · [Optimization](optimum.md) · [Checks](checks.md)

## One emitter in each interior

Work in five dimensions. Set the anti-de Sitter radius and the receiver's tuned tension to one, so that $\kappa_5^2=6$ in stress units. The receiver joins two identical interiors. In each, a **single** timelike layer at $r=e=9/5$ joins pure anti-de Sitter space on the inside to the outgoing Vaidya–AdS metric on the outside,
$$
 ds^2=-f\,du^2-2\,du\,dr+r^2d\Omega_3^2,\quad
 f=1+r^2-\mu(u)/r^2,\quad T_{uu}=\mathcal P/(4r^3),\quad
 \mathcal P=-d\mu/du\ge0 .
$$
The core has its own retarded coordinate and zero mass. Let
$$
 A=\sqrt{1+e^2},\quad D=\sqrt{A^2-\mu/e^2},\quad C_e=2A-1/A .
$$
The source proper time satisfies $d\tau_e=D\,du$ outside and $d\tau_e=A\,du_{\rm in}$ inside. For $0\le\mu\le8$ the minimum exterior $f$ on the retained annulus exceeds 1.77. The vacuum core excludes the singular continuation of a positive mass Vaidya solution to zero radius. Stress at the interfaces is idealized as thin layers.

Orient the normal on both sides of **this layer** toward larger $r$. Outside it has components $(-1/D,D)$ in $(u,r)$. The principal extrinsic curvatures are
$$
 K^\theta_{\theta,-}=A/e,\qquad K^\theta_{\theta,+}=D/e,\qquad
 K^\tau_{\tau,-}=e/A,\qquad
 K^\tau_{\tau,+}=\frac{e+\mu/e^3}{D}+\frac{\mathcal P}{2e^2D^3}.
$$
The positive power term follows from $\Gamma^r_{uu}=(f_u+ff_r)/2$. Write $[K]=K_+-K_-$. The Israel law gives the **total** surface density and pressure, with no separate source tension,
$$
 \Sigma=-[K^\theta_\theta]/2=\frac{A-D}{2e},\qquad
 p_e=\frac{[K^\tau_\tau]+2[K^\theta_\theta]}6
 =\frac{\Sigma}3\left(\frac{C_e}{D}-1\right)+
 \frac{\mathcal P}{12e^2D^3}.
$$
The emitted current at the static surface is $J_e=\mathcal P/(4e^3D^2)$. Direct differentiation gives $d\Sigma/d\tau_e=-J_e$. The normal balance is $J_e=-\Sigma\bar K^\tau_\tau+3p_e\bar K^\theta_\theta$, where a bar averages the two sides of the emitting interface. The static area entails no pressure work.

## The rate restriction

Here $D\le A<C_e$ so $p_e\ge0$. The surface dominant energy condition $|p_e|\le\Sigma$ is equivalent to
$$
 0\le\mathcal P\le L(\mu)=2e D^2(A-D)(4D-C_e).
$$
The factor $4D-C_e$ is positive throughout this example. At mass 8 the upper power is 7.84920113 per unit retarded time. Taking $p_e=\Sigma$ saturates the allowed rate. At smaller masses the cap first increases and then decreases. In particular
$$
 L(\mu)/\mu=\frac{2D^2(4D-C_e)}{e(A+D)}
 \le \frac{3+2e^2}e=\frac{79}{15}.
$$
The ratio increases with $D$ since both $D^2/(A+D)$ and $4D-C_e$ increase. Thus $\mu(u)\ge8\exp(-79u/15)$ for $u\ge0$. Finite source proper time implies finite $u$ because $D$ is bounded away from zero.

## The light cone and the receiver

Choose the outgoing characteristic $u=0$ at which the emitting layer has mass parameter 8 and the receiver has $a=2$, $R=0$. Take a vacuum gap of that mass for the preceding retarded times, with no earlier beam credited to the budget. Source and receiver events on this initial light ray are **not simultaneous**. Outgoing radial rays have constant $u$. Imposing switch-on on a common spacelike slice instead would require an initial travel calculation. A step in power keeps $\mu$ continuous. If power must also start continuously from zero, arbitrarily short smooth ramps approximate the optimum.

Use the [receiving wall junctions](../HDBLAST_SHELL_TIMING_20261218/timing.md) with fixed potential $V=1/8$, $B=1+V$, $R$ radiation density, $\sigma=B+R$, $H$ expansion per unit receiver proper time, $x=\sigma+H$. The wall absorbs all the incoming radiation. Define $z=1/a$, $s=1/2-z$, $Y=a^4R$. The angular condition gives $d\tau/du=ax$. It follows that
$$
 H^2=\sigma^2-1-z^2+\mu z^4,\qquad
 \frac{du}{ds}=\frac1{xH},\qquad dY=-\frac{d\mu}{2x}.
$$
Indeed the incident current and normal pressure on one side are both $\mathcal P/(4a^3(ax)^2)$. With both faces counted, $dY=2a^4 J\,d\tau$. These equations include normal recoil through the mass law. The total received heat per unit solid angle is $\int dY/a$. The radiation pressure work is $\int (Y/a)\,d\log a$. Their difference gives $Y_f/6$ in the receiver frame. The emitted energy from the two sources measured in their own frames is $e^2(D_f-D_0)$. Those local measures differ because the clocks, radii and velocities differ. There is no extra matter component attributed to this same mass parameter.

This constructs a finite spacetime region with a regular center on each side, conditional on the stated classical layer stresses and absorption law. It prescribes the pressure supporting the source and does not derive its stability, a quantum emitter or a physical mechanism maintaining it.

## Relation to previous work

The [earlier HDblast source constraint](https://github.com/maldonado-research/HDblast/blob/82eb7f93f4f16539aa365160151b71f7a64b9445/research/HDBLAST_GRAVITATING_PREPARATION_20261204/constraints/emitter.md) tests the mass that can initially sit on a specified tube. [Deep-source transport](https://github.com/maldonado-research/HDblast/blob/82eb7f93f4f16539aa365160151b71f7a64b9445/research/HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/README.md) considers a contracting receiver. The present calculation fixes an expanding branch and imposes the temporal junction throughout emission.

[Mann, Nagle and Terno](https://arxiv.org/abs/1801.01981) study pressure and timelike-to-null transitions for collapsing shells. [Booth et al.](https://arxiv.org/abs/1809.10412) study a radiating layer between Vaidya regions, including its acceleration. A [November 2026 preprint by Bobula and Fazzini](https://arxiv.org/abs/2611.31399) uses an effective quantum-gravity model of collapse and matches radiative fluxes across an evaporation surface. These are comparisons of geometric methods. No black hole, evaporation law or measured luminosity is required here.

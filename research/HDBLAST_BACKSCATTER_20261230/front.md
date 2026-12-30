# Which rays can get back in time?

[Study](README.md) · [Independent calculation](front.py) · [Clock and angle test](angle.md) · [Radial control](../HDBLAST_STREAMS_20261230/evolution.md)

**Two rays leaving the same wall at the same instant can reach different walls first.** On the absorbing background, an inward radial test ray from the initial receiver reaches the emitter at age 0.22245. A nearly tangent test ray with inward speed 0.005 meets the receiver again at 0.38376. A speed of 0.5 leaves the particle between the walls at 0.516. This concerns first crossings during a specified interval. There is no conclusion about permanent escape.

## Independent propagation

Use the absorbing version of the radial model with the same [inputs](launch.csv), an empty initial gap, and no force from the probes. In outgoing Vaidya the lapse $a=1/(b+y)$ and mass $m$ are functions of emitter age $u$ alone. Evolve $m'=-4L/a$ and reconstruct the emitter density from the junction equation. Use $dU=a\,du$, inverse radius $z=1/r$ and

$$
 D=1+z^2-mz^4,\qquad F=\tfrac12\partial_zD=z-2mz^3 .
$$

Here $D$ is local to this note. Rescaling the metric by $z^2$ gives $-D\,dU^2+2\,dU\,dz+d\Omega_3^2$. For a massless probe put $P=p_z=-r^2p_r>0$, $\ell=p_\theta$ on its great circle and $\lambda=\ell/P$. The null Hamiltonian with $U$ as time is $-p_U=(DP+\ell^2/P)/2$. A dot denotes $d/dU$. Hence

$$
 \dot z=(D-\lambda^2)/2,\qquad \dot P=-FP,\qquad
 \dot\lambda=F\lambda,\qquad \dot\theta=\lambda.
$$

These equations pass smoothly through a turning point. At launch take unit local energy, inward normal speed $\mu>0$, $k=d\log R/d\tau$ and $\sigma=9/8+\rho$ with receiver proper time $\tau$. The wall frame gives

$$
 \ell=R\sqrt{1-\mu^2},\quad P=\frac{R(1+\mu)}{\sigma+k},
 \qquad \lambda=(\sigma+k)\sqrt{\frac{1-\mu}{1+\mu}} .
$$

The initial radial coordinate increases if $\mu<k_0/\sigma_0=\sqrt{33}/9\simeq0.638285$. Inward motion relative to the receiver is possible even then. At the emitter put $B=z/a$. The energy and inward speed in its rest frame are $E=aP(B^2+\lambda^2)/2$ and $\mu_s=(B^2-\lambda^2)/(B^2+\lambda^2)$.

## Two thresholds for rays from the initial receiver event

For $R^2<6m$, $F_z=1-6mz^2<0$ everywhere between the walls. The expanding absorbing receiver and decreasing mass make the final time the tightest check. At age 0.516 we find $R^2\simeq27.22$ and $6m\simeq28.90$. Larger $\mu$ then gives strictly larger $z$ until the first contact of either ray. The faster inward ray starts with smaller $\lambda$ and larger $\dot z$. While its $z$ is greater, its logarithmic $\lambda$ growth is smaller, so its $\lambda$ stays smaller. At a first equality of radii the derivative of the difference of inverse radii would still be positive, a contradiction. A radial ray keeps $\lambda=0$.

First hits at the source by a common deadline form an upper interval in $\mu$. First recaptures by the receiver form a lower interval. Numerically, for the initial event and deadline 0.516, the cutoffs are approximately **0.63986962** and **0.00725428**, respectively. Rays between the cutoffs remain in the gap at the deadline.

| Initial inward speed | First exit by 0.516 | Emitter age at exit | Emitter age at radial turn |
|---:|:---|---:|---:|
| 1 | Emitter | 0.22245062 | — |
| 0.95 | Emitter | 0.24472949 | — |
| 0.9 | Emitter | 0.27131259 | — |
| 0.8 | Emitter | 0.34067028 | — |
| 0.7 | Emitter | 0.43983218 | — |
| 0.64 | Emitter | 0.51581713 | — |
| 0.6 | None | — | 0.05172270 |
| 0.5 | None | — | 0.16028107 |
| 0.005 | Receiver | 0.38375758 | — |
| 0.001 | Receiver | 0.16661881 | — |

An independent necessary condition for recapture follows from $q=\lambda^2/2$ and $q_R=(\sigma+k)^2/2$. The receiver satisfies $\dot z_R=D_R/2-q_R$. For the absorbing radiation wall the equations for $\rho,k$ give

$$
 \frac{d}{dU}\log(q/q_R)=2(F-F_R)+8R(\sigma+k)\rho.
$$

Until recapture the first term is nonpositive. At recapture one needs $q\ge q_R$. Since the initial ratio is $(1-\mu)/(1+\mu)$, this requires $\mu\le\tanh(4\int \rho\,d\tau)$. Integrating over the full interval gives an upper bound about 0.020744.

For illustration, test rays with direction-independent intensity over the inward hemisphere in four spatial dimensions have crossing energy proportional to $3\mu\sqrt{1-\mu^2}\,d\mu$. Integrating over the two intervals gives 45.384% reaching the source and 0.00789% recaptured by the receiver. This is an infinitesimal probe **at the initial event**. The actual source starts at zero power. These fractions cannot be applied to the whole emission history.

## Earliest arrival and recoil

Let $v$ be the outgoing light label at departure and $T(v)$ the emitter age at impact. At fixed $u$, differentiate the test ray at $v=0$. With $Z=z_v$ and $W=\lambda_v$ one gets

$$
 \dot Z=F Z-\lambda W,\qquad
 \dot W=F W+F_z\lambda Z,\qquad
 Z(0)=-a_0(\sigma_0+k_0)^2\frac{\mu}{1+\mu},\quad W(0)=0.
$$

The initial values subtract the ray derivatives from the derivatives of its launch data, using $\rho_0=0$. Then $Z<0$ and $W\ge0$ until contact. At a transverse emitter hit the age slope is $S=T'(0)=-2Z/[a(B^2-\lambda^2)]$. Integrating $\dot\theta_v=W$ with $\theta_v(0)=-a_0\lambda_0$ allows the independent check $-P Z-\ell\theta_v=C_0$ from the [angle identity](angle.md), where $C_0=(d\tau/du)_0$.

For an ordered, single return cone with zero power at launch, the region between its leading ray and the source carries only outgoing Vaidya data until first impact. In the absence of other incoming matter or earlier recapture, the same leading ray and source impact apply if the returning particles gravitate. This uses the radial constraints integrated from the emitter. For the slope one also needs regular one-sided first derivatives at the leading ray, with vanishing returning stress there, and unchanged launch derivatives. Later rays and receiver trajectories can differ. In particular the **recapture** threshold above uses only the absorbing solution.

Suppose $L(v)=L_N v^N+o(v^N)$ and fraction $f$ of the incident energy is sent back on that cone. Write $T_*=T(0)$, $\Delta=u-T_*$ and use a star for the first impact. To leading order the energy returning to the emitter per unit $u$ is

$$
 L_-(u)=f L_N c_N\Delta^N+o(\Delta^N),\qquad
 c_N=\frac{E_*}{C_0 S^{N+1}} .
$$

The receiver gets $L(v)dv/C(v)$ per solid angle from radial emission. The return multiplies energy by $E_*$ and maps the label interval by $dv/du\to1/S$. For radial returns $E_*S=C_0$ and $c_N=S^{-(N+2)}$. If the source immediately redirects all arriving energy radially outward, its excess pressure is $(1+\mu_s)L_-/s^3$. With the same imposed net power and pressure ratio, its first velocity change relative to absorption is

$$
 y-y_{\rm abs}=-\frac{A_*(1+\mu_{s*})}{(N+1)\Sigma_*s_*^3}
 f L_N c_N\Delta^{N+1}+o(\Delta^{N+1}),
 \qquad A=\sqrt{1+s^2+y^2}.
$$

Changes to the other smooth terms in the acceleration enter at higher order. The recorded piecewise-linear program has $N=1$ within the first knot. The original smooth wave has $N=2$. Numerical coefficients printed for $N=2$ use the interpolated trajectory as an approximation to its background.

## A diffuse test pulse has a different onset power

Consider only direct first hits of test rays from the same absorbing geometry. At the radial ray let $d=1-\mu$, $g=P(0)/P$. Since $\lambda^2=(\sigma_0+k_0)^2 d\,g^2/(2-d)$, differentiating the inverse-radius equation at $d=0$ gives

$$
 z_d=-\tfrac14(\sigma_0+k_0)^2 g\int_0^U g\,dU,\qquad
 b_d=\left.\frac{\partial T}{\partial d}\right|_{0,0}
 =-\frac{2z_d}{a_*B_*^2}\simeq0.40755935 .
$$

The age expansion is $T=T_*+S v+b_d d+o(v+d)$. The local map is smooth to first order and $S>0$. Only $d\lesssim\Delta/b_d$ contributes at the onset. With the diffuse density above, the power integral uses $3\sqrt{2d}\,[1+O(d)]$ times the single-cone term with $\Delta$ replaced by $\Delta-b_d d$. Thus

$$
 \frac{L_-^{\rm diffuse}}{f L_N}\sim
 \frac{3\sqrt2\,c_N}{b_d^{3/2}}\,
 {\rm B}(3/2,N+1)\,\Delta^{N+3/2}.
$$

Here $\mathrm B$ is Euler's beta function. The coefficients are about 0.053877 for $N=1$ and 0.007124 for $N=2$. A smooth quadratic launch would therefore give a power rising as $\Delta^{7/2}$ in this test, while a discrete radial fraction retains the earlier $\Delta^2$ term. A continuous angular distribution with backreaction and possible repeated encounters requires a separate evolution.

## Computation

Run **python3 -IB front.py**. It integrates the background and rays with fourth-order Runge–Kutta steps aligned to luminosity knots, at one and two steps per knot. The code refines sampled first crossings inside a step by bisection and reintegration. For threshold searches only, the control metric extends through the walls to locate endpoint roots. First-exit tests on each side at offsets of $10^{-8}$ in $\mu$ check the classifications. A one-sided finite difference checks the angular delay. The two runs agree within $10^{-8}$ in the printed diagnostics. Sampling and refinement do not prove continuum error bounds.

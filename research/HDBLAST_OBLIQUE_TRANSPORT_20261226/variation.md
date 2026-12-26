# Which clock defines a brighter pulse?

[Study](README.md) · [Tangent calculation](variation.py) · [Simultaneous launch](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) · [Radial benchmark](../HDBLAST_LATE_RECEPTION_20261219/radial.md)

The beam is tilted by a small angle $\theta$ in the local emitter frame. The azimuths are isotropic and every particle has the same outward direction cosine $1-\delta=\cos\theta$. The leading response is linear in $\delta$, hence quadratic in the angle. **Whether the late pulse looks brighter depends on when the observer opens the measurement window.** The same calculation supplies a comparison independent of the clock origin.

Use the simultaneous vacuum launch with the emitting layer at $e=1.8$, the receiver initially at 2, and mass parameter 8 on each side. Let $t=0$ be when a radial marker from launch would first reach the moving receiver at inverse radius $z_0\simeq0.40539201703575862$. The marker has negligible stress. Let $t_1=3.671418026706$, $t_2=t_1+1$ in wall proper time. All derivatives below are taken at $\delta=0^+$.

## Results in the fixed launch model

Write $M$ for mean incident energy per area and time over one wall time unit, including both faces. Write $\mathscr R_2$ for the stored radiation density at closing. The radial reference has $M_0\simeq8.3978854\times10^{-7}$ and $\mathscr R_{2,0}\simeq3.3392647\times10^{-6}$. Entries are the pair of **fractional derivatives** $(M'/M_0,\mathscr R_2'/\mathscr R_{2,0})$, per unit $\delta$.

| Window selection | Hold emitter energy current fixed at given state | Hold normal stress fixed at given state |
|---|---:|---:|
| Same proper ages from the radial marker | $+1.09307,\ -0.18105$ | $+1.54106,\ +0.84126$ |
| Same elapsed ages from each beam's first arrival | $-1.89400,\ -2.47370$ | $-1.44600,\ -1.45139$ |
| End at the same receiver radius, duration one | $+1.23239,\ -0.07411$ | $+1.65733,\ +0.93050$ |

The delayed first arrival moves a receipt-triggered observation later, when the receiver has grown and incident flux has fallen. Multiplying a table entry by $\delta$ gives the first-order fractional change, with no control on large angles. Even a clock reset has launch-dependent effects. Under the [earlier null-ray convention](../HDBLAST_STATIC_EMITTER_20261218/source.md) with radial reception already at radius 2, the first-arrival derivative falls from 1.14422 to 0.37468. Both reset derivatives for fixed normal stress then become positive, about 0.15478 and 0.26234. These are different initial data.

## Two conserved quantities

Take a spherically symmetric metric $g=h_{AB}dx^A dx^B+r^2d\Omega_3^2$ with two-dimensional Lorentzian base. Define
$$
 f=(\nabla r)^2=1+r^2-\mu/r^2,\qquad K^A=\varepsilon^{AB}\nabla_B r ,
$$
choosing the orientation so the Kodama vector $K$ is future directed on the untrapped branch. Work in units $G_{ab}-6g_{ab}=6T_{ab}$. Until rays cross in the time-radius projection, the stress of one occupied cone has $T_{AB}=n p_Ap_B$ for a representative null momentum $p$ and nonnegative weight $n$. The angular pressure is generally positive. The base Einstein equations give
$$
 \nabla_A\mu=4r^3(T_A{}^B-\delta_A^B T_C{}^C)\nabla_B r,\qquad
 \nabla_A\nabla_B r=\varphi h_{AB}-2rT_{AB},
$$
where $T_C{}^C$ is the **base** trace and the scalar $\varphi$ drops out below. For example, the first identity follows by differentiating $\mu=r^2(1+r^2-f)$ and using the traced and trace-free parts of the second equation.

Contraction of the first equation with $p^A$ gives zero. Along a geodesic, the derivative of $\mathcal E=-p\cdot K$ is $-p^a p^b\nabla_a K_b$. The purely angular term vanishes since $K^A\nabla_A r=0$. The base term contracts $\varepsilon_B{}^C\nabla_A\nabla_C r$ with $p^Ap^B$ and vanishes both for the metric term and for $T_{AC}\propto p_Ap_C$. Hence **$\mu$ and $\mathcal E$ stay constant along each ray**, even for a time-dependent metric. Their values can differ between rays.

Normalize the emitted energy to one. Then $\mathcal E=b=\sqrt{1+e^2-\mu/e^2}$, and the angular momentum squared is $\ell^2=e^2(2\delta-\delta^2)$ by spherical symmetry. The outward radial velocity in affine parameter is $p^r=\sqrt{b^2-f\ell^2/r^2}$. These identities apply to a single projected stream. Multiple concurrent cones need not conserve either quantity separately.

## Linearized arrival map

Set $A=\sqrt{1+e^2}$, $C=2A-1/A$, $\Sigma=(A-b)/(2e)$ and $L=2eb^2(A-b)(4b-C)$. Write $J_0=L/(4e^3 b^2)$ for the radial saturated surface current at given mass. Introduce a family of emitter laws
$$
 J_e=\frac{J_0}{1-\lambda\delta},\qquad T_{nn,e}=(1-\delta)J_e,\qquad 0\le\lambda\le1.
$$
The endpoints hold fixed, respectively, the energy current and normal stress at the same surface state. Only the second endpoint keeps the stiff pressure saturated. The junction requires $p_e=\Sigma-e(J_0-T_{nn,e})/(3b)$. These laws presume that the layer can supply the required stress. At $\lambda=0$, $\Sigma$ has exactly its radial time history in emitter proper time.

Define a mass label $v$ by $\mu_v=-L(\mu)$ with $\mu(0)=8$. Use outgoing null coordinates
$$
 ds^2=-e^{2\psi} f\,dU^2-2e^\psi\,dU\,dr+r^2d\Omega_3^2,\qquad \psi(U,e)=0.
$$
At emission $d\Sigma/ds=-J_e$ and $ds=b\,dU$ for source proper time $s$, so $U_e=(1-\lambda\delta)v$ with zero at launch. Write $q=e^2/b^2$ and $z=1/a$ at reception radius $a$. For the outward branch,
$$
 e^\psi\frac{dU}{dr}=
 \frac{1}{f}\left(\frac{1}{\sqrt{1-f\ell^2/(b^2r^2)}}-1\right)
 =\frac{\delta q}{r^2}+O(\delta^2).
$$
In this gauge $p_r=-e^\psi p^U=O(\delta)$, so $\partial_r\psi|_U=2rT_{rr}=O(\delta^2)$ for bounded stream weight, including bounded steps at the leading edge. This removes lapse perturbations at first order on the finite regular segment. Integrating on each ray gives
$$
 U_w=(1-\lambda\delta)v+\delta q(1/e-z)+O(\delta^2).
$$
Put $B=9/8$, $Y=a^4\mathscr R$, $\sigma=B+Yz^4$, $H=\sqrt{\sigma^2-1-z^2+\mu z^4}$, $x=\sigma+H$, $k=z/x$. Write a dot for $d/dt$. From $\dot z=-Hz$ and $e^\psi\dot U_w=k$ we have
$$
 \dot v=k+\delta\left[k\{\lambda-q_v(1/e-z)\}-q zH\right]+O(\delta^2),
 \qquad q_v=-L/b^4,\qquad \dot s=(1-\lambda\delta)b\dot v .
$$
The coefficients are evaluated on the varying state, so the tangent equation includes the variation of $k$.

The wall-frame energy per unit emission energy is $\omega_w=bz/(\sigma+Hc_w)$, where $c_w$ is the normal direction cosine at the receiver. This follows by resolving $K$ in the wall frame. Since $1-c_w^2=\ell^2 z^2/\omega_w^2$,
$$
 c_w=1-\delta q x^2+O(\delta^2).
$$
For total absorption on both faces the mass equation gives
$$
 \dot\mu=-L\dot v,\qquad
 \dot Y=-\frac{\dot\mu}{2(\sigma+H c_w)},\qquad Q=z^4\dot Y .
$$
These equations reproduce the radial expansion and include the altered normal recoil. The [program](variation.py) differentiates them directly at zero angle.

## Launch boundary and observation clock

The ray with $v=0$ meets a vacuum receiver just before the beam arrives. With $D_0=q_0(1/e-z_0)$ its arrival age changes by $\delta d+O(\delta^2)$ where $d=D_0/k_0$. Through that short interval the wall follows its vacuum motion. At the instant of radial first reception the two histories are on opposite sides of a moving front. To initialize the **outer variation valid at fixed positive age**, subtract the illuminated radial velocity from the vacuum velocity at launch and multiply by $d$. This gives the starting perturbation for $(z,\mu,Y,s)$
$$
 (0,\ L_0D_0,\ -L_0D_0/(2x_0),\ -b_0 D_0).
$$
It is an extrapolated tangent, not a negative initial energy. When resetting the clock at the actual first arrival the starting perturbation is $(-dH_0z_0,0,0,0)$ instead.

If both ends of the window move by $\delta\zeta$ the two fractional slopes change by
$$
 \zeta\left(\frac{Q(t_2)-Q(t_1)}{M_0},
             \frac{Q(t_2)}{\mathscr R_{2,0}}-4H(t_2)\right).
$$
All factors in parentheses are radial. The reset uses $\zeta=d$. For a window ending at the common radius $a_0(t_2)\simeq25.8075293$, use $\zeta=-\partial_\delta\log a(t_2)/H(t_2)$. Changing the initial clock by an arbitrary first-order offset changes this last $\zeta$ by exactly the opposite offset. The radius comparison therefore needs no identification of first light, assuming a measurement of the areal radius.

## A local test with two observables

Let $F=(F_M,F_R)$ denote the first column of the fixed-radius slopes and $G$ the second. At the radial solution the tangent equations are affine in $\lambda$, with the same homogeneous operator for all policies. For fractional changes $m=M/M_0-1$ and $r=\mathscr R_2/\mathscr R_{2,0}-1$,
$$
 \binom{m}{r}= F\,\delta + (G-F)\,\lambda\delta+O(\delta^2).
$$
The determinant $F_M G_R-F_R G_M\simeq1.26957$ is numerically nonzero. Thus these two responses separate the angle perturbation and the product $\lambda\delta$ to first order within the assumed family. The mean by itself does not. The closing density changes sign at $\lambda\simeq0.07377$ on this radius convention and at $\lambda\simeq0.17710$ on the radial clock. At exactly zero tilt the parameter $\lambda$ remains unidentifiable. These comparisons grant knowledge of the reference and both quantities. They supply no observational precision, guarantee for a larger source family or higher-dimensional detection.

## Reproduction

Run **python3 -IB variation.py** with the standard library. The script integrates the radial solution and its one-sided tangent by fourth-order Runge–Kutta, comparing 256 and 512 steps per unit window with four times as many steps before opening. It checks an additional tangent for $\dot x=2(B^2-1)-2(x-B)^2-z^2+Q(1-c_w)$, the heat and pressure work identity $\Delta(zY)=\int z\,dY-\int H zY\,dt$ and its variation, the affine dependence at $\lambda=1/2$, and both independent clock initializations. Numerical signs and slopes are supported by refinement, without interval error enclosures.

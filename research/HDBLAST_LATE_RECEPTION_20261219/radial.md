# Less radiation now can mean higher flux later

[Overview](README.md) · [Calculation](radial.py) · [Stationary source junction](../HDBLAST_STATIC_EMITTER_20261218/source.md) · [First return](../HDBLAST_FIRST_ECHO_20261219/clock.md)

A spherical control experiment separates **instantaneous flux** from **radiation already on the wall**. Use maximum allowed power until at least the first gravitational return to the emitter. Lower the power for a while, then resume maximum power. At every later finite wall age reached by the resumed emission, the incident flux exceeds that of uninterrupted maximum power. The radiation density and the comoving radiation yield remain strictly lower. This holds for finite reductions, including a temporary shutoff, within the stationary family specified below.

The source retains more mass when it runs below its limit. Here that raises its subsequent power limit. At the late times considered, the extra expansion of the wall is too small to erase this effect. The subsequent higher flux does not undo the accumulated deficit.

## Example at matched wall ages

Let $u$ measure **emitter proper time from launch** and $\tau$ measure **wall proper time from first receipt**. A comoving wall observer is geodesic in the induced spherical metric. Compare two such observers at equal $\tau$. The rays they receive generally left their respective sources at different $u$.

Use one half of the instantaneous power limit on $0.55<u<0.60$ and the full limit otherwise. $Q$ is the absorbed energy per unit wall area and proper time, including both faces. $\mathscr R$ is the local wall radiation density. Changes are relative to uninterrupted maximum power.

| Wall age $\tau$ | Full schedule $u$ | Modified $u$ | Full $Q$ | Modified $Q$ | Flux change | Density change |
|---:|---:|---:|---:|---:|---:|---:|
| 2.81140536 | 0.575 | 0.57494507 | $2.215913\times10^{-5}$ | $1.113422\times10^{-5}$ | −49.7533% | −2.1103% |
| 3.67141803 | 0.650 | 0.64937066 | $2.366269\times10^{-6}$ | $2.405227\times10^{-6}$ | +1.6464% | −3.6308% |
| 4.54978972 | 0.700 | 0.69898224 | $2.388940\times10^{-7}$ | $2.439509\times10^{-7}$ | +2.1168% | −3.2805% |

The enhancement compares schedules at a given age. Both columns of flux decrease across these sample ages.

## Which histories are admissible?

Use the common launch, $e=1.8$, two identical outgoing gaps, perfect absorption, wall tension $B=9/8$ and unit anti-de Sitter length. In each gap write $U$ for retarded Vaidya time, $\mu$ for its mass parameter and
$$
 A=\sqrt{1+e^2},\qquad b=\sqrt{A^2-\mu/e^2},\qquad C=2A-1/A,
 \qquad L(\mu)=2eb^2(A-b)(4b-C).
$$
The static junction gives $du=b\,dU$ and $-d\mu/dU=\alpha L$, where $0\le\alpha\le1$ enforces outgoing radiation and the dominant energy condition. The source proper flux per unit area is $J_e=\alpha L/(4e^3b^2)$. At a fixed mass a lower $\alpha$ reduces this flux and requires a lower pressure,
$$
 \Sigma=\frac{A-b}{2e},\qquad
 p_e=\Sigma-\frac{(1-\alpha)L}{12e^2b^3}.
$$
For a strictly stiff spherical layer $p_e=\Sigma$ at fixed radius, $\alpha=1$ is forced. This experiment permits pressure adjustment as in the [earlier comparison class](../HDBLAST_EMITTER_LAUNCH_20261218/radii.md). It supplies a separate spherical test. It cannot be interpreted as a spherical mode generated at linear order by an angular return, or as an independently adjustable power with the stiff equation of state.

## Equations on a common physical clock

Set $z=1/a$ for receiver radius $a$, $Y=a^4\mathscr R$, $H=\dot a/a>0$, $x=B+\mathscr R+H$, $W=x-B$, $\Delta=B^2-1$. A dot denotes $d/d\tau$. The wall junction and the two incident currents give
$$
 H^2=(B+\mathscr R)^2-1-z^2+\mu z^4,\qquad
 \dot U=z/x,\qquad \dot u=bz/x,\qquad
 Q=\frac{\alpha L z^5}{2x^2},\qquad
 \dot{\mathscr R}+4H\mathscr R=Q .
$$
Thus $\dot Y=-\dot\mu/(2x)$ and
$$
 \frac{d}{d\tau}(a^3\mathscr R)=a^3 Q-Ha^3\mathscr R .
$$
The second term is the work rate per unit solid angle. All histories have $\mu=8$, $Y=0$, $z\simeq0.40539201703575862$ at first receipt.

Define $\xi=\int_\mu^8 dm/L(m)$. Eliminating $\mathscr R$ gives a convenient system,
$$
 \dot{\log a}=H=\frac{x^2-1-z^2+\mu z^4}{2x},\qquad
 \dot x=2\Delta-2W^2-z^2,\qquad
 \dot\xi=\alpha z/x .
$$
Here $\dot{\log a}$ denotes $d(\log a)/d\tau$. The terms proportional to the flux cancel in $\dot x$. Each schedule means its value on the arriving ray, $\alpha=\alpha(u(\tau))$. This is a reparametrization by a strictly increasing clock.

## Sign proof for finite changes

Start comparing at the wall reception of $u_*=V(0)\simeq0.504909407$, the first possible return time **at the emitter**. Up to this event both histories are saturated. The [timing bounds](../HDBLAST_FIRST_ECHO_20261219/clock.md) and [earlier estimates](../HDBLAST_CAUSAL_REPLY_20261218/order.md) give, for all subsequent wall ages,
$$
 z<0.134,\qquad H>0.463,\qquad 1.588<x<1.844,\qquad
 \mu+2xY<10,\qquad L<18.1 .
$$
In particular $\dot x=z^2[1-2(\mu+2xY)z^2]>0$. Also $b>1.689$ at $u_*$ and is nondecreasing. Consequently
$$
 L_\mu=\frac{16b^2-3(4A+C)b+2AC}{e}>0.25 ,
$$
since the right side increases on this interval. The bound on $b$ uses the saturated law $\Sigma=g/[8+(g/\Sigma_0-8)\exp(gu)]$ with $g=3A/e-e/A$, initial mass 8 and $u_*>0.5049$. The [program](radial.py) checks the constants with rational arithmetic.

Use subscripts 1 and 2 for full and modified power. Take differences at fixed $\tau$,
$$
 r=\log(a_2/a_1),\qquad p=x_2-x_1,\qquad m=\xi_1-\xi_2 .
$$
The system in $(\log a,x,-\xi)$ is cooperative. Indeed the partial derivatives of $H$ in these variables are
$$
 H_{\log a}=(z^2-2\mu z^4)/x,\qquad H_x=1-H/x,\qquad H_{-\xi}=Lz^4/(2x).
$$
Both off-diagonal terms are positive. The second equation has off-diagonal derivative $2z^2$ in $\log a$. The third equation for $-\xi$ increases with $\log a$ and $x$ and contains a nonnegative additional forcing $(1-\alpha_2)z_2/x_2$ relative to full power. These signs persist along the straight segment joining the two states since $0<H<x$ there. Integrating the state Jacobian over this segment yields a linear difference system with nonnegative off-diagonal entries and nonnegative forcing. Adding a sufficiently large constant to its diagonal by exponential rescaling on any finite interval and iterating the integral equation proves $r,p,m\ge0$. In particular
$$
 \dot m=z_1/x_1-\alpha_2 z_2/x_2\ge0.
$$
A reduction on a set of positive duration makes $m>0$ thereafter.

Set $w=r+p$. The coefficient of $p$ in $\dot w$ is at most $1-4(0.463)<0$. The larger inverse radius is $z_1$. Thus
$$
 \dot w\le 2.63 z_1^2 w+\frac{18.1}{2(1.588)} z_1^4 m .
$$
Since $z_1$ decays at least exponentially at rate 0.463 and $m$ is nondecreasing, integration yields, once $m>0$,
$$
 \frac wm\le \exp\left(\frac{2.63(0.134)^2}{2(0.463)}\right)
 \frac{18.1(0.134)^4}{8(1.588)(0.463)}<0.00105 .
$$
Whenever full power has resumed on the arriving ray, integrate $d\log L/d(-\xi)=L_\mu$ to obtain
$$
 \log(Q_2/Q_1)\ge 0.25 m-5r-2p/1.588>0.244 m>0 .
$$
While a reduction is active the expression has the extra term $\log\alpha_2$, and at complete shutoff $Q_2=0$.

For the yield, put $M=\mu_2-\mu_1>0$ after a reduction. Subtract the two conservation laws and integrate by parts from the common state to the comparison age,
$$
 Y_2-Y_1=-\frac{M}{2x_2}
 -\int\frac{M\dot x_2}{2x_2^2}\,d\tau
 +\int\dot\mu_1\left(\frac1{2x_1}-\frac1{2x_2}\right)d\tau<0 .
$$
Each integral contributes nonpositively. Since $z_2\le z_1$, the density $Y_2 z_2^4$ is also strictly smaller. This conclusion holds during the reduction as well as afterwards.

## Linear response to an arbitrary shortfall

Write $\alpha=1-\epsilon\beta(u)$, $\epsilon\ge0$, for bounded nonnegative input after $u_*$. To first order evaluate $\beta$ on the unperturbed ray, since the base control is constant. Use smooth or piecewise smooth inputs and one-sided limits at jumps. Let $h=(r,p,m)^T$ now denote derivatives of the above differences at $\epsilon=0$. With $k=z/x$ the equations become
$$
 \dot h=Dh+(0,0,k)^T\beta,\qquad
 D=\begin{pmatrix}
 (z^2-2\mu z^4)/x & 1-H/x & Lz^4/(2x)\\
 2z^2 & -4W & 0\\
 k & k/x & 0
 \end{pmatrix}.
$$
For the transition matrix $\partial_\tau\Phi(\tau,s)=D(\tau)\Phi(\tau,s)$, $\Phi(s,s)=I$, the Volterra kernel for $h$ is $\Phi(\tau,s)(0,0,k(s))^T$ on $s\le\tau$. Integrate it against $\beta(u(s))\,ds$ starting at reception of $u_*$. Equivalently, in emitter labels replace $k(s)\,ds$ by $du/b$. The two output kernels follow by taking the row combinations
$$
 \delta\log Q=-\beta-5r-2p/x+L_\mu m,\qquad
 \delta\mathscr R=\frac{Hp-(z^2-2\mu z^4)r-Lz^4m/2}{x}.
$$
Only flux has an instantaneous term. The same inequalities give a strictly positive delayed flux kernel. Differentiating the yield identity gives a strictly negative density kernel for a positive past impulse.

For the unit shortfall on $(0.55,0.60)$ the derivatives $(\delta\log Q,\delta\log\mathscr R)$ are $(0.03491359,-0.07170132)$ at the wall age corresponding to baseline $u=0.65$ and $(0.04407989,-0.06463583)$ at baseline $u=0.70$.

## Reproduction and limits

Run `python3 -I -B radial.py` with Python 3.12 or later, standard library, assertions enabled. The nonlinear integrator uses emitter proper time and variables $(\mu,z,Y,\tau)$. It aligns fourth-order Runge–Kutta steps with the switches and solves for equal wall ages. The independent clock check evaluates the exact source law at $\int_0^u\alpha(v)\,dv$. The integrated heat minus work agrees with $zY$ to within $2\times10^{-12}$. One-sided differences at amplitudes 0.001 and 0.0005, extrapolated to zero, check the three fractional variations to within $2\times10^{-8}$. The program compares maximum step sizes $1/2048$ and $1/4096$. The table gives numerical estimates. The sign proof uses analytic bounds.

The comparison assumes homogeneous emission and deposition, no additional incoming matter and the stated stationary pressure adjustment. It gives no sign theorem for angular perturbations, moving emitters or a microscopic plasma.

# A sharp arrival-time bound for a gravitating shell

[Overview](README.md) · [Bulk equations](bulk.md) · [Pre-existing radiation](warm.md) · [Smooth null shells](vaidya.md) · [Numerical tests](audit.md)

## Geometry and signs

Retain two identical spherical interiors in five dimensions. Set the AdS length and tuned tension to one, so that $\kappa_5^2=6$ in the normalized stress units. The bulk satisfies $G_{AB}-6g_{AB}=6T_{AB}$. At the wall let $U$ be the velocity, $n$ the normal from either interior toward the wall, $a$ the areal radius and $t$ wall proper time. Use $H=\dot a/a$, $k=a^{-2}$, $C=1+k$, $\mu=a^2[1+a^2-(Dr)^2]$ at the wall, and $u=\mu/a^4$. Put $J=-T_{Un}$, $P_n=T_{nn}$ on **one** side. Positive $J$ flows from the retained region to the wall. The bulk note uses its own slice variables.

The surface density and pressure, including tension, are $\sigma=1+\rho$ and $-1+p$. Use the ordinary interior branch of the [HDblast junctions](https://github.com/maldonado-research/HDblast/blob/fd352f8cd7a4654dcac07f0f0f927424738a8162/research/HDBLAST_INCIDENT_WAVE_WALL_JUNCTION_20261120/junction/NORMAL_PRESSURE.md). The angular and temporal matching conditions read
$$
 n(r)=a\sigma,\qquad n\cdot D_U U=1-2\rho-3p.
$$
Since $U(r)=aH$, the mass definition gives the first equation below. Surface conservation, the bulk mass gradient, and the normal acceleration give the other three.
$$
\begin{aligned}
 H^2&=\sigma^2-C+u,\\
 \dot\rho&=2J-3H(\rho+p),\\
 \dot\mu&=-4a^4(\sigma J+HP_n),\\
 \dot H&=k-2u-3\sigma(\rho+p)-2P_n .
\end{aligned}
\tag{1}
$$
For the last line use $D^2_{UU}r/a=-1-u-2P_n$ and add $\sigma(1-2\rho-3p)$ to obtain $\ddot a/a$. Differentiation of the constraint gives the same result for $H>0$. The normal force remains present for perfect reflection. The pressure work in the mass law counts once. In the wall rest frame $d(a^3\sigma)/dt=2a^3J-(-1+p)\,d(a^3)/dt$ per unit solid angle. The two copies contribute to the local exchange, whereas $\mu$ denotes one mass parameter throughout. Identifying its change with heat would miss both a factor depending on motion and the tension.

## Specify the wall before asking about timing

Let $\rho=V+R$, $p=-V+R/3$ with fixed $V$ and radiation-like density $R\ge0$. Set $B=1+V$. No additional time-dependent source or hidden wall sector is included. Assume $H>0$, $\mu\ge0$ and $P_n\ge |J|$ along the history. This last hypothesis holds for opposed radial light beams and a radial free massless scalar. It can fail for oblique or massive particles and magnetic stress. Require $B>\sqrt{1+a_0^{-2}}$ for the global optimization below. This supplies a uniform expansion floor. It is stronger than what is needed for the instantaneous algebra.

Define
$$
 x=H+\sigma,\quad q=R+\frac{u}{2x}=\frac{x+C/x}{2}-B,\quad
 h=x-B-q=\frac{x-C/x}{2},\quad F=k-4xq.
$$
Then $h\ge\sqrt{B^2-C}>0$, $h\le H\le x-B$, and $q$ increases strictly with $x$ at given radius. From (1)
$$
 \dot x=F-2(P_n-J),\qquad
 \dot q+4Hq=-\frac{u F}{2x^2}-\frac{2h}{x}(P_n-J).
 \tag{2}
$$
The first cancellation uses $\dot R=2J-4HR$. The second uses $\dot C=-2Hk$ and $H-h=u/(2x)$. Equivalently $\dot q=-4hq-uk/(2x^2)-2h(P_n-J)/x$. Thus the instantaneous density $R$ never exceeds $q_0$. The best **later** density is a different question because energy deposited early dilutes.

For a narrow pulse let $I,O$ denote nonnegative incident and returning **fluences** per face, the integrals of $(P_n\pm J)/2$ in proper time. In a regular thin limit at fixed radius, with bounded states and vanishing duration, (1) gives
$$
 \Delta R=2(I-O),\qquad \Delta H=-2(I+O),\qquad \Delta x=-4O .
$$
The final $\mu$ follows from (1), including the change of $\sigma$ and $H$ during transfer. If $O=0$, $\Delta\mu=-2a^4x\,\Delta R$ exactly in this limit. Spending all available mass raises $R$ to $q$ and leaves $H=h$. If $I=O$ the energy deposit vanishes but $H$ decreases. Fluences must keep the states on the allowed branch. These are limits of smooth pulses, with no distributional products assumed.

## The optimal arrival radius

Take $R_0=0$, $a_f>a_0$ and $\mu_0>0$. Among the stated junction histories the sharp supremum at $a_f$ is
$$
 \boxed{ R_f^{\rm sup}=\frac{\mu_0}{2a_f^4[B+H_{\rm free}(b)]} },\qquad
 H_{\rm free}(a)=\sqrt{B^2-1-a^{-2}+\mu_0/a^4},
$$
$$
 b=\min\{a_f,\max\{a_0,\sqrt{2\mu_0}\}\}.
 \tag{3}
$$
For $\mu_0=0$ the ceiling is zero. The extremizing limit waits until $b$, absorbs a purely incoming pulse in the wall frame, and then expands freely. The result permits **either sign** of the net flux on competing histories.

**Proof.** Use $N=\log(a/a_0)$ and $F_\pm=\max(\pm F,0)$. From (2)
$$
 x_N\le g(N,x)=\frac{F_+}{h}-\frac{F_-}{x-B}.
$$
In fact the exact shortfall is
$$
 g-x_N=\frac{2(P_n-J)}H
 +\frac{F_+(q-R)}{Hh}+\frac{F_-R}{H(x-B)} .
 \tag{4}
$$
All three terms are nonnegative. For $F<0$ the largest allowable $H$ minimizes the loss per unit log growth, which means $R=0$. For $F>0$ the smallest allowable $H$ maximizes the gain, which means $\mu=0$. The function $g$ is locally Lipschitz in $x$ along the admissible region since both denominators stay positive.

On the free trajectory before absorption $F=k-2\mu_0/a^4$. Its first change from negative to positive is at $a=\sqrt{2\mu_0}$. At the impulse $x$ is unchanged. On the freely diluting mass-free leg $F$ stays nonnegative once it has reached zero, since in general
$$
 \dot F+4(x-B)F=2Hk+8(x-B)(P_n-J).
$$
Thus the proposed trajectory solves $X_N=g(N,X)$ almost everywhere with the same initial $x$. This includes an immediate impulse or one at the final radius. Scalar comparison gives $x\le X$ throughout, hence $R_f\le q(x_f,a_f)\le q(X_f,a_f)$. Immediately after the full impulse $R=\mu_0/[2b^4(B+H_{\rm free}(b))]$. Subsequent dilution gives (3).

One can quantify the cost of escape. Let $d=g-x_N$ in (4) and $\ell=[g(N,X)-g(N,x)]/(X-x)$ when different and zero otherwise. For continuous regular solutions up to $T=\log(a_f/a_0)$,
$$
 X_f-x_f=\int_0^T e^{\int_s^T \ell\,dN}d(s)\,ds,\qquad
 R_f^{\rm sup}-R_f=\frac{X_f-x_f}{2}\left(1-\frac{C_f}{X_f x_f}\right)+\frac{u_f}{2x_f}.
$$
Any return flux of positive integrated intensity costs strictly positive final density in this comparison. So does a finite duration with $0<R<q$ away from $F=0$.

**Sharpness.** Choose a smooth nonincreasing mass profile in $N$ from $\mu_0$ to zero in an interval of width $\epsilon$ adjoining or straddling the optimal time. Impose $P_n=J=-H\mu_N/(4a^4x)$ and solve $R_N=-4R-\mu_N/(2a^4x)$ with the positive Friedmann root. These histories have $R\ge0$, and $H$ is bounded below. Equation (2) bounds $q$ and hence $x$, so $x_N=F/H$ is bounded independently of width. Across the shrinking interval $x$ changes by $O(\epsilon)$ or less. This proves convergence to (3). At an interior switch $F=0$ and its change there is $O(\epsilon)$, so (4) bounds the final gap by $O(\epsilon^2)$. At an endpoint with nonzero $F$ the generic bound is $O(\epsilon)$. No finite width maximizer is implied. The [retarded Vaidya construction](vaidya.md) realizes such incoming null flux locally in an untrapped collar. For the full trajectory to admit the initial static exterior patch at the wall, take $\mu_0<a_0^2(1+a_0^2)$. No regular engine at the center or microscopic absorption law has been established.

## Why a light orbit enters a radial problem

Before the pulse the static vacuum metric function is $f(r)=1+r^2-\mu_0/r^2$. A nonradial null geodesic obeys $\dot r^2=E^2-L^2 f(r)/r^2$ in affine parameter. The maximum of $f/r^2$ is at $r^2=2\mu_0$, the unstable circular light orbit of the corresponding vacuum extension. The identity $H_{\rm free}^2=B^2-f(a)/a^2$ makes the same point a minimum of the wall expansion rate. The pulse rays themselves are radial. A circular orbit need not even lie in the retained region throughout. No photon capture is invoked. [Adding initial radiation](warm.md) moves the optimum.

For $B=9/8,\ a_0=2,\ a_f=6,\ \mu_0=8$, $H_{\rm free}(2)=\sqrt{33}/8$ and $H_{\rm free}(4)=\sqrt{15}/8$. The gain factor is $(9+\sqrt{33})/(9+\sqrt{15})=1.145388155\ldots$. This compares equal initial bulk mass parameters at equal final radius. Fixing incident proper fluence, final proper time or emission data would define a different optimization. Even at the optimum $R_f/V\simeq0.01534$. None of these numbers determines a temperature.

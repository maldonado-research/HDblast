# From the ray to the first signal

Use the [matched ingoing geometry](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md) and [optimal path theorem](../HDBLAST_ECHO_GEOMETRY_20261213/optimum.md) for a timelike round shell with two identical inward faces. All claims about the maximizing ray refer to that domain. Our probe is infinitesimal. The internal echo and the radial null dust are separate from this probe.

## Direction and timing

On one face take $w=1/r=U+By$, with $U=1/a$, $B=1+e-H$, $dx=dt/a=ds/a_0=B\,dv$. Here $v$ is advanced time, $s$ the internal clock and $a_0$ the contact radius. On dividing the bulk metric by $r^2$ one has
$$
 d\hat s^2=-Gdx^2-2dx\,dy+d\Omega_3^2,\quad
 G=1+2Ay+Qy^2,\quad A=3a(e+p),\quad
 Q=1-M(6U^2+4UBy+B^2y^2).
$$
$G$ in this note is a metric coefficient. $M$ is the mass function. The angular maximizer is a great-circle ray with
$$
 Y'=(h^2-G(x,Y))/2,\qquad h'=-D h,\qquad
 D=G_y(x,Y)/2,\quad h=\theta'>0 .
$$
Use $Y=0$ at both endpoints and $Y>0$ between them. Its angular reach is $\Theta=\int h\,dx$, with $\ell=\int dx$ the reach of light restricted to the shell.

In the physical metric the comoving unit velocity and inward normal at the shell are $\partial_x/a$ and $(-\partial_x+\partial_y)/a$. A null tangent proportional to $(1,Y',h)$ therefore has signed normal component divided by frequency $(h^2-1)/(h^2+1)$. Let $\lambda=\log h_e$, $\mu_e=\tanh\lambda>0$, $\mu_f=-\tanh\log h_f>0$, with subscripts for emission and reception. The tangential fractions are $b_e=\sqrt{1-\mu_e^2}$ and $b_f=\sqrt{1-\mu_f^2}$. Conservation of angular momentum gives
$$
 g=\omega_f/\omega_e=\frac{a_e b_e}{a_f b_f}.
$$
The starting and ending radii here need not equal $a_0$.

Vary just the emission coordinate $x_e$ or reception coordinate $x_f$ with the background held fixed. The functional is $\int L\,dx$ with $L=\sqrt{G+2Y'}$. Its derivative with respect to $Y'$ is $1/h$ and the ray satisfies the Euler equation. The endpoint term for a moving limit at fixed depth is $L-Y'L_{Y'}=(h+1/h)/2$. Hence
$$
 \boxed{-\partial_{x_e}\Theta=1/b_e,\qquad
 \partial_{x_f}\Theta=1/b_f.}
$$
The ray varies differentiably locally by the crossing and nondegeneracy checks below, on smooth patches. This relation uses the envelope of reachable angles. It does not assume a constant radius or a constant speed.

## Spreading and the absence of a caustic

Vary $\lambda$ at fixed emission point and initial great-circle direction. Put $T=Y_\lambda/h$ and $W=(\log h)_\lambda$ at fixed $x$. Linearization gives
$$
 T'=hW,\qquad W'=-G_{yy}hT/2,\qquad
 \theta_\lambda=T,\qquad
 T_{\theta\theta}=(6M/r^2-1)T,\quad T(0)=0,\quad T_\theta(0)=1.
$$
Angles in the last equation start at zero. For $M\ge0$ the derivative of $T_\theta\sin\theta-T\cos\theta$ equals $6M r^{-2}T\sin\theta$. Thus $T/\sin\theta$ cannot decrease below its initial limit one before a first zero. This excludes such a zero at $0<\theta<\pi$ on the regular segment. In particular $Y_\lambda=hT>0$ at landing. Also $Y'_f<0$, so the crossing is transverse. Neighboring free rays can be continued a small distance in the smooth extension when taking derivatives.

At fixed $x$ the variation $(0,hT,T)$ is orthogonal to the ray and has physical length $rT$. The other two variations rotate the great circle with scale $r\sin\theta$. The launch solid angle is $\operatorname{sech}^3\lambda\,d\lambda\,d\Omega_2$. The transverse three-volume per unit launch solid angle at reception, before reflection, is therefore
$$
 \boxed{\mathcal A=a_f^3\,T_f\,\sin^2\Theta/b_e^3.}
$$
Changing the cut of the beam adds multiples of the null tangent, leaving this screen metric invariant. A projected footprint in the receiver's spatial surface would carry an extra factor $1/\mu_f$. The [field calculation](signal.md) uses the transverse screen.

## Bounds without shooting

The [preceding windows](../HDBLAST_ECHO_GEOMETRY_20261213/windows.csv) have $0.008<A<0.034$, $-2<Q<0$ and $|Q_y|<9$ for $0\le y\le.01$. The earlier proof gives $Y<.000864$. Thus
$$
 0<A-2.045Y\le D\le A\le B_*,
$$
where $B_*$ is the whole-window upper bound on $A$. The decreasing $h$ crosses one, so $l=1-2B_*\ell\le h^2\le 1/l=L_*$. Write $\langle\cdot\rangle$ for the $x$ average and $Y_m=\max Y$. We have $\langle h^2\rangle=\langle G\rangle$ and $0\le G-1\le2B_*Y_m$ along the ray.

Reset $x_e=0$. Integrate $2Y'=h^2-G$ to $x$ and subtract the mean. The result is the double integral of $h^2(u)-h^2(v)+G(v,Y(v))-G(u,Y(u))$ over $0<u<x<v<\ell$ divided by $\ell$. Bound the first difference by $2B_*L_*(v-u)$, the other by $2B_*Y_m$. It follows that
$$
 2Y(x)\le x(\ell-x)(B_* L_*+2B_*Y_m/\ell),\quad
 Y_m\le Y_*=\frac{B_* L_*\ell^2}{8(1-B_*\ell/4)},\quad
 Y(x)\le4Y_* x(\ell-x)/\ell^2 .
$$
Integrating $(h^2)'=-2D h^2$ gives
$$
 h_e^2-1=\langle G-1\rangle+2\int(1-x/\ell)D h^2 dx,\qquad
 1-h_f^2=-\langle G-1\rangle+2\int(x/\ell)D h^2 dx .
$$
Bound the weighted integrals using five equal panels for the longer flights and one for each short flight. Intersect panel and whole-window bounds before widening for depth. Substitute the resulting two differences $d,e'$ into $d/(2+d),e'/(2-e')$.

### A tighter independent launch estimate

Along the ray let $F=\int_0^x D\,dx$. Since $G=1+2DY+P Y^2$ with $P=-Q-YQ_y\in[0,2.09]$, integrating $(e^F Y)'$ gives
$$
 h_e^2=\frac{\int e^F(1+P Y^2)dx}{\int e^{-F}dx}.
$$
The mean of $F$ lies between $\int(1-x/\ell)A\,dx$ and that expression minus $2.045\,Y_*\ell/3$ by the parabolic bound. For $Z=F-\langle F\rangle$, $|Z|\le f=B_*\ell<1$. Both means of $e^{\pm Z}$ are at least one. The logarithm is 1-Lipschitz there, and $|\langle\sinh Z\rangle|\le f^3/[6(1-f)]$ by the vanishing linear term. Therefore
$$
 -\frac{f^3}{6(1-f)}
 \le \lambda-\langle F\rangle
 \le \frac{f^3}{6(1-f)}+1.045 Y_*^2.
$$
Use $\lambda-\lambda^3/3\le\tanh\lambda\le\lambda$ and intersect with the first estimate. This avoids differencing very close flight times.

### Area and amplitude

The code bounds $k=6Mw^2-1$ between $k_0,k_1$ with $1.6<k_0\le k_1<1.8$. Positivity of the Volterra kernel in $T=\theta+\int_0^\theta(\theta-z)k(z)T(z)dz$ gives bounds by the constant solutions $\sinh(\sqrt{k_i}\theta)/\sqrt{k_i}$. Since $h$ crosses one and $D\le B_*$, $h\le e^{B_*\ell}\le 1/(1-B_*\ell)$. With $\ell\le\Theta\le\ell/(1-B_*\ell)$, set $t=\Theta^2$ and $z=k t$ using their full bounds. Then
$$
 1-t/6\le\sin\Theta/\Theta\le 1-t/6+t^2/120,\quad
 1+z_{\min}/6\le T_f/\Theta\le 1+\frac{z_{\max}}{6(1-z_{\max}/20)} .
$$
These follow from the alternating sine series and the positive hyperbolic series. All quantities used by the [replay](replay.cjs) are bounded with integers in units of $10^{-24}$ and outward rounding, including square roots. We allow $4.699999\le a_0\le4.7$ throughout. The coefficient bounds in flight.csv give the possible values of the expressions in [the signal calculation](signal.md). Smooth-wave hypotheses are **additional** to the bounds on these expressions.

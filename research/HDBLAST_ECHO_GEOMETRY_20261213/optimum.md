# Which path reaches farthest?

For the [optical windows](optics.md), the supremum of angular separation is attained by a **bulk null geodesic**. Its radius at each advanced time is unique on one chosen side. The ray stays strictly inside the shell between launch and reception. Requiring even one intermediate visit to the shell strictly reduces the accessible angle. This holds for any finite subdivision of a qualifying window.

## 1. Domain and coefficients

Use the [exact matching](gr.md) and the propagation domain in [the optical comparison](optics.md). Set
$$
 dx=dt/a=ds/a_0=B\,dv,\qquad
 0\le x\le\ell<.12,\qquad
 U=1/a,\quad w=1/r=U+By,\quad y\ge0 ,
$$
with $\ell>0$. The clock $x$ on the shell labels an entire ingoing surface of advanced time $v$. Both endpoints have $y=0$. Assume the Vaidya metric is available at least on $0\le y\le.01$. Compare paths within the stated metric domain only. A competing path may go deeper if the same metric extends there. A change of side at the shell can be folded into $y\ge0$ by reflection. No unmodeled route through a different region is included.

Write $d\theta$ for nonnegative arc length on the unit three-sphere. Future causal curves satisfy
$$
 d\theta^2\le G(x,y)dx^2+2\,dx\,dy,\qquad
 G=1+2Ay+Qy^2,\qquad
 Q=1-M(6U^2+4UBy+B^2y^2).
$$
Here $dx\ge0$. At $dx=0$ one has $d\theta=0$, $dy\ge0$. Use continuous physical coefficients $A=3a(e+p)$, $B=1+e-H$, $a,M$ with the [window bounds](reach.py)
$$
 0<A<.034,\qquad 1<B<1.03,\qquad
 4.56<a<4.65,\qquad 9.4<M<9.5.
$$
For every $y\ge0$ the coefficients of $y^2,y^3,y^4$ in $G$ are strictly negative because $6M>a^2$. Hence **$G$ is strictly concave in depth**. Within $0\le y\le.01$ one has $-2<Q<0$ and
$$
 |Q_y|\le9.5(4\cdot1.03/4.56+2\cdot1.03^2\cdot.01)<9,\qquad
 -.021<G_y/2\le .034,\qquad G\ge1-.0002 .
$$

## 2. A ray that first returns at the specified time

Seek a depth $Y(x)$ and angular speed $h(x)>0$ along a great circle. Shoot with
$$
 Y'=(h^2-G(x,Y))/2,\qquad h'=-G_y(x,Y)h/2,\qquad
 Y(0)=0,\qquad 1\le h(0)\le e^{.034\ell} . \tag{1}
$$
Primes denote $x$ derivatives. The right sides are continuous in $x$ and locally Lipschitz in $(Y,h)$. Use their polynomial formulas slightly past $Y=0$ solely to test crossings by continuous dependence.

Until a return or exit from the strip, $h(0)e^{-.034x}\le h(x)\le e^{.055\ell}<1.007$ and
$$
 Y'\le(1.007^2-1+.0002)/2<.0072,\qquad Y\le .0072\ell<.000864 .
$$
Thus an exit through the upper boundary is impossible. These bounds permit continuation through the first return or to $\ell$, whichever comes first.

At any point $x_0$ with $Y=0$ and $h=1$, equation (1) gives
$$
 Y(x)=-\tfrac12 A(x_0)(x-x_0)^2+o((x-x_0)^2).
$$
Indeed $Y'(x_0)=0$, so $G(x,Y)=1+o(|x-x_0|)$ and $h'(x_0)=-A(x_0)$. This argument needs no derivative of $A$. A first return from positive depth therefore has $Y'<0$. In particular it persists under small changes of the launch when it occurs before $\ell$.

At the lower launch $h(0)=1$ the extended solution goes negative immediately. Fix a small positive $x<\ell$ where it is negative. Nearby launches just above one start at positive slope but still have negative extended depth at that $x$, so they return before $\ell$. At the upper launch $h(x)\ge e^{.034(\ell-x)}$. Since $G\le1+2(.034)Y$ for $Y\ge0$, one has $Y'+.034Y\ge(h^2-1)/2>0$ for $x<\ell$, giving $Y(\ell)>0$.

Among launches in $(1,e^{.034\ell}]$, returning before $\ell$ and staying positive through $\ell$ are disjoint relatively open conditions. For the latter use positive initial slope near zero and a positive minimum on the remaining compact interval. Both conditions occur, so connectedness gives a launch with $Y>0$ on $(0,\ell)$ and $Y(\ell)=0$.

**Geodesic check.** Put $W=Bh$, $w=U+BY$, $\mathcal F(w,v)=1+w^2-M(v)w^4$. From the coordinate change,
$$
 G(x,Y)=\mathcal F/B^2+2(U_x+B_xY)/B .
$$
Substitution into (1) gives
$$
 w_v=(W^2-\mathcal F)/2,\qquad W_v=-(w-2Mw^3)W,\qquad \theta_v=W .
$$
These are the [null ray equations](rays.md) in the metric divided by $r^2$. For example, $dv/d\lambda=1/W$ gives unit angular speed in the parameter $\lambda$ along the great circle and solves the advanced geodesic equation. The null condition then gives the remaining radial equation since $dv/d\lambda>0$. Restoring the conformal factor preserves the unparametrized null geodesic.

## 3. Optimality among all causal paths

Along any competing curve use $Y,h$ at its current $x$. For $dx>0$, the arithmetic–geometric mean inequality and then concavity give
$$
 \begin{aligned}
 d\theta
 &\le \left(\frac h2+\frac{G(x,y)}{2h}\right)dx+\frac{dy}{h}\\
 &\le h\,dx+d\!\left(\frac{y-Y}{h}\right).
 \end{aligned} \tag{2}
$$
The last line uses (1) and the tangent line to $G$ at $Y$. At $dx=0$ both right sides equal $dy/h\ge0$. Integrating between shell endpoints cancels the exact differential, even with corners or radial segments. Thus the maximum is
$$
 \Theta=\int_0^\ell h(x)\,dx<1.007\ell<\pi .
$$
The constructed ray attains this angular length and shortest endpoint separation. Equality in (2) requires $y=Y$ and $d\theta=h\,dx$ wherever $dx>0$ almost everywhere, with no depth change at $dx=0$. Continuity fixes the whole radial path. A second solution of (1) returning from positive depth would itself obey the same optimality argument, hence must coincide in depth and speed. The great-circle direction and choice of reflected copy remain free.

## 4. The exact cost of intermediate returns

Fix $0=x_0<x_1<\dots<x_n=\ell$ with $n\ge2$. Require the path to meet the shell at each $x_i$, allowing arbitrary angular positions and instantaneous changes of direction. The maximum $\Theta_{\rm via}$ equals the sum of the subinterval maxima. The triangle inequality gives the upper bound. Rotating the individual maximizing rays to continue along one great circle attains it, since the total is below $\pi$. Write $Z,g$ for the resulting piecewise depth and angular speed, with $Z$ continuous at the joins.

For this broken null path substitute $2Z'=g^2-G(x,Z)$ into (2) and keep both differences exactly. One obtains
$$
 \boxed{\displaystyle
 \Theta-\Theta_{\rm via}=
 \int_0^\ell
 \frac{(h-g)^2+G(x,Y)+G_y(x,Y)(Z-Y)-G(x,Z)}{2h}\,dx>0 .}
$$
Both the squared speed difference and the tangent-line remainder are nonnegative. At each interior prescribed visit $Z=0$ while $Y>0$. Strict concavity keeps the remainder positive on a neighborhood of that visit. The [finite bounds](optics.md) quantify the loss for five pieces without solving the shooting problem numerically.

In a homogeneous isotropic model confined to the shell with a single freely accessible local speed $c(t)\ge0$, the corresponding radius of causal reach is $\min(\pi,\int c(t)\,dt/a(t))$. Below saturation the integrals simply add, even for a time-dependent speed. The comparison concerns **geometric reach**. An active transmitter that waits a time $\delta$ at every launch would lose $4\omega\delta$ over five launches relative to one at constant angular speed $\omega$, assuming every leg exceeds the wait and there is no saturation. A physical test would need calibrated clocks, independently controlled emission delays, coupling to the fastest paths and access to the actual front. The gap alone does not identify the number of spatial dimensions.

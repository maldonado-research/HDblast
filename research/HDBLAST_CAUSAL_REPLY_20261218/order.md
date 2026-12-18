# Ordering return signals by the mass history

For every terminal receiver radius $2<a_f\le\infty$, full allowed power gives the latest receiver deadline and the earliest inward return whenever return is possible by that deadline. Both times use the same retarded coordinate. The vacuum gives the opposite bounds. Each of these two backgrounds has a unique critical emitter radius for return by the deadline. Increasing $a_f$ strictly lowers both critical radii.

These statements concern a radial **test signal** sent inward at first possible reception. The background still has purely outgoing radiation and perfect absorption at the receiver. A finite reflected energy would change the background.

## One clock for both legs

Use the [common launch slice](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) and the [static power bound](../HDBLAST_EMITTER_LAUNCH_20261218/radii.md). Take $e_{\rm DEC}<e<2$, with $1.635<e_{\rm DEC}<1.636$. In either copy of the gap the metric is
$$
 ds^2=-r^2 F(1/r,\mu)\,du^2-2\,du\,dr+r^2d\Omega_3^2,
 \qquad F(z,\mu)=1+z^2-\mu z^4 .
$$
The receiver starts at $u=0$, $a=2$. The first possible launch has label
$$
 d(e)=\int_e^2\frac{dr}{f_8(r)},\qquad f_8(r)=1+r^2-8/r^2 .
$$
Primes denote derivatives in global $u$. The mass per side is 8 through $d(e)$, then $0\le -\mu'=\mathcal P\le L_e(\mu)$. We use three properties proved in the static power bound. The cap is Lipschitz in mass, increases with $e$ at fixed positive mass and obeys $L_e(\mu)\le5.5\mu$. Thus mass stays positive. Scalar ODE comparison puts every admissible mass history between the full-power solution below and 8 above. At fixed $u$, the full-power mass is nonincreasing in $e$ because a larger emitter starts earlier and has a higher cap. Schedules can be continued beyond their deadlines for comparison.

Write
$$
 z=1/a,\quad Y=a^4R,\quad B=9/8,\quad \delta=B^2-1=17/64,\quad
 \sigma=B+Yz^4,\quad H=\sqrt{\sigma^2-F(z,\mu)},\quad x=\sigma+H .
$$
The expanding receiver obeys
$$
 z'=-xH,\qquad Y'=\frac{\mathcal P}{2x},\qquad (z,Y)(0)=(1/2,0).
$$
Before launch $H=H_0(z)=\sqrt{\delta-z^2+8z^4}$. Define
$$
 G(z)=\int_z^{1/2}\frac{dt}{(B+H_0(t))H_0(t)},\qquad G(z_1)=d(e).
$$
The common launch bounds give $1/4<z_1<1/2$. Let $u_f$ be the time at $z_f=1/a_f$, with $z_f=0$ at infinity. If $z_1\le z_f$ there is no time for a return.

## Smaller mass gives a later deadline

Put $W=x-B$. Eliminating $Y$ and differentiating $x^2-2\sigma x=-F$ cancels the terms containing $\mu'$ and $Y'$. For $z>0$,
$$
 W^2-\delta=-z^2+(\mu+2xY)z^4,\qquad
 z'=f=\frac{F(z,\mu)-x^2}{2},\qquad
 x'=g=\frac{x}{z}\big[2\delta-2W^2-z^2\big].
$$
Initially $W=\sqrt{33}/8<.719$, an upper barrier since $g<0$ there. Also $H\ge1/8$ from the initial range $0\le z\le1/2$. Using $-d\mu=2x\,dY$ gives
$$
 \mu+2BY\ge\frac{8B}{B+.719},\qquad
 H^2\ge\delta-z^2+\frac{8B}{B+.719}z^4
 \ge\delta-\frac{B+.719}{32B}>.463^2 .
$$
Hence $.463<W<.719$ and $1.588<x<1.844$. The time to $z=0$ is below $.5/(1.588\cdot.463)<.681$. The original equations in $(z,Y)$ remain regular there. We also have
$$
 \mu+2xY\le\mu+\frac{1.844}{1.588}(8-\mu)<10,\qquad W\le\sqrt\delta+2z .
$$
Indeed when $W>\sqrt\delta$, the identity for $W^2-\delta$ gives $W-\sqrt\delta<10z^4\le2z$.

Use the ordered coordinates $(z,y)$ with $y=2z-x$. Both derivatives $(f,2f-g)$ increase as $\mu$ falls. Their off-diagonal partial derivatives are $x>0$ and $-D_*$, respectively. In terms of partial derivatives in the original $(z,x)$ coordinates,
$$
 D_*=g_z+2g_x-2f_z+4x
 =\frac{2(W^2-\delta)(x-2z)}{z^2}
 +3x-\frac{8xW}{z}-4z+4\mu z^3 .
$$
Here $x>2z$ and $-4z+4\mu z^3\le2$. For $W\le\sqrt\delta$ the first term is nonpositive and $3x+2-8xW/z<0$. For $W\ge\sqrt\delta$ the first term is at most $4(W+\sqrt\delta)(x-2z)/z$, so
$$
 D_*\le3x+2-8(W+\sqrt\delta)-4(W-\sqrt\delta)x/z
 \le3(1.844)+2-16\sqrt\delta<0 .
$$
The bounds on $z,W$ and $W-2z$ are linear inequalities in $(z,y)$, so the signs hold along the entire segment between two physical states.

Suppose $\mu_2\le\mu_1$ from the common start. Write $\Delta z=z_{(2)}-z_{(1)}$ and similarly for $y$, reserving $z_1$ for the first-light value. Subtract the equations, changing the mass first at state 1 and then integrating the state Jacobian along the segment at mass $\mu_2$. The resulting linear system for $(\Delta z,\Delta y)$ has nonnegative off-diagonal entries and nonnegative forcing. On each compact interval with $z>0$ its coefficients are bounded. Adding a sufficiently large multiple of the identity by an exponential rescaling makes every entry nonnegative, so successive integration gives $\Delta z,\Delta y\ge0$. Thus the second receiver reaches $z_f$ no earlier.

In fact $\partial_z f|_y=z-2\mu z^3-2x>-6$, so
$$
 (\Delta z)'\ge -6\Delta z+\tfrac12 z_{(1)}^4(\mu_1-\mu_2).
$$
Integration and continuity give a strictly later deadline even for $z_f=0$ if the masses differ on a set of positive measure before the earlier deadline.

## The inward leg and its threshold

For $d(e)\le u_f$, propagate the inverse radius $b=1/r$ by
$$
 b'=\tfrac12 F(b,\mu),\qquad b(d(e))=z_1 .
$$
This is the radial inward null ray. A future causal curve with $du>0$ has $db/du\le F(b,\mu)/2$, and future null segments with $du=0$ move outward. The ray therefore gives the earliest possible return. Delaying its start leaves less time and starts it at a smaller $b$.

Count a return if the ray reaches $1/e$ by $u_f$, allowing equality at the limiting time. For comparison alone continue the same equation past the target. The solution stays finite since $(\arctan b)'\le1/2$ and $u_f<.681$. It increases strictly because $F$ starts positive and along the ray
$$
 F'=\tfrac12 F_b F-\mu' b^4 .
$$
Consequently the sign of $b(u_f)-1/e$ distinguishes an early return, equality and a miss. The continuation assigns no metric to the core. For $a_f=\infty$, equality means a limiting comparison with the receiver clock.

At fixed $e$, lower mass increases $b'$ at fixed $b$. Scalar comparison and the deadline ordering therefore put the largest terminal $b$ at full power and the smallest in vacuum. Vacuum serves as an ideal probe background and a limit of arbitrarily weak immediate emission. Zero power supplies no reflected photon.

Now increase $e$ on either extremal background. The launch label decreases, $z_1$ increases and the mass history is pointwise no larger. By the old launch time the new ray has strictly larger $b$. Scalar uniqueness and comparison preserve this strict order up to the old deadline, and the new deadline is at least as late. Meanwhile $1/e$ decreases. Hence the return margin is **strictly increasing in $e$** wherever defined. It is continuous up to the limiting radii by continuous dependence on the launch time and parameters in the original equations, with $-z'$ uniformly positive through $z=0$.

To see that each margin crosses zero, first take $e\uparrow2$. The ray then starts at $b=1/2$ with a positive time remaining and the target tends to $1/2$. At the other end, if first reception just coincides with the deadline, the margin is negative since $z_f<1/2<1/e$. Otherwise extend to $e_{\rm DEC}$, where both backgrounds are vacuum. Since $f_8$ increases and $H_0^2\ge15/64$,
$$
 d>\frac{.164}{f_8(1.8)}+\frac{.2}{3}>.159,\qquad
 (B+H_0)H_0\ge(9+\sqrt{15})\sqrt{15}/64>.77 .
$$
Thus $1/2-z_1>.77d$ and $G(0)<.65$. Since $F(t,8)\le33/32$, the vacuum return time obeys
$$
 u_{\rm ret}=3d+2\int_{z_1}^{1/2}\frac{dt}{F(t,8)}
 >\left(3+\frac{2(.77)}{33/32}\right)d>.65 .
$$
Even the infinite-radius deadline is missed.

It follows that each $a_f$ gives unique thresholds
$$
 e_{\rm DEC}<e_{\rm full}(a_f)<e_{\rm vac}(a_f)<2 .
$$
The middle inequality is strict because full power lowers the mass immediately at the vacuum threshold. Between the two thresholds, full power returns and sufficiently weak positive emission misses. Above the vacuum threshold the guarantee assumes a probe sent at first possible reception. Each threshold decreases strictly as $a_f$ increases, since the same ray gains time, and tends to its value at infinity by continuity.

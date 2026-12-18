# A moving emitter stays below the returning light

At launch radius $e=1.8$, the [surface marker model](../HDBLAST_EMITTER_RESPONSE_20261218/layer.md) stays below radius $1.82$. Any test signal sent back by the receiver at or after first reception stays above $1.8247$ through the last emission that can arrive by receiver radius 6. The elementary check below also covers every [admissible static power history](../HDBLAST_STATIC_EMITTER_20261218/source.md) at this radius. Run `python3 -I -B motion.py` for the [rational inequalities](motion.py).

## How far the layer can move

Use emitter proper time, $v=\dot r$, $A=\sqrt{1+r^2+v^2}$, $D=\sqrt{A^2-\mu/r^2}$ and $\Sigma=(A-D)/(2r)$. Start at $r=e$, $|v|\le .01$, $\mu=8$, $z_j=1/2$. Take any finite collection of positive marker gains $h_j$ summing to one, with $T_j>0$. Write
$$
 Z(r)=\frac{e^3}{e^3+r^3},\qquad
 \dot z_j=\frac{1+(e/r)^3}{2T_j}(Z(r)-z_j),\qquad
 F=\sum_j h_j(z_j-1/2).
$$
With $f(r)=(3+2r^2)/(r\sqrt{1+r^2})$ and $g=f(e)$, the stiff layer has
$$
 \dot v=3A^2/r-r-A(g+F),\qquad
 J=\Sigma(g-8\Sigma+F),\qquad
 \dot\Sigma=-6\Sigma v/r-J.
$$

To see the confinement directly, let $S(r)=-1/(2r^2)$ and $C=(A-gr/2)/r^3$. Split the energy used in the marker model into a radial potential, a kinetic term and a penalty for deviations from $Z$,
$$
 \mathcal E=
 \int_e^r\frac{g+Z(t)-1/2-f(t)}{t^3}\,dt
 + C(r,v)-C(r,0)
 +\sum_j h_j\int_{Z(r)}^{z_j}[S(r)-S(Z^{-1}(w))]\,dw .
$$
The last integrals are nonnegative since $S$ increases and $Z$ decreases. Direct differentiation gives $\dot C=-Fv/r^3$ and $\partial_r C(r,0)=(g-f(r))/r^3$. Using $S'=1/r^3$, the velocity terms cancel, leaving
$$
 \dot{\mathcal E}=\sum_j h_j\dot z_j[S(r)-S(Z^{-1}(z_j))]\le0.
$$

For $1.78\le r\le1.82$, the radial numerator vanishes at $e$ and has derivative above $.126$. Indeed $-f'=(3+4r^2)/(r^2(1+r^2)^{3/2})$ decreases and $-Z'=3Z(1-Z)/r\le .75/1.78$. The potential is therefore at least $.126(r-e)^2/(2\cdot1.82^3)$. Either radial boundary costs over $4.18\cdot10^{-6}$. The kinetic term $v^2/[r^3(A+\sqrt{1+r^2})]$ costs over $4.23\cdot10^{-6}$ at $|v|=.0103$. Initially $\mathcal E<4.17\cdot10^{-6}$, so both limits are strict for the entire evolution.

## From local flux to power in outgoing time

The target fractions lie in $(.491,.509)$, so each $z_j$ stays there and $|F|<.009$. Initially $\Sigma<.203$ since $A-D$ is largest at zero speed for fixed mass and radius. While $J\ge0$, $r^6\Sigma$ cannot increase, giving $\Sigma<.203(e/1.78)^6<.218$. Then $J/\Sigma>.80$, $D=A-2r\Sigma>1.24>|v|$, and the logarithmic derivative of $\Sigma$ is bounded. These strict inequalities exclude a first loss of positive density, outward flux or the untrapped branch.

Since $\dot u=1/(D+v)$ and $\dot\mu=-4r^3J(D+v)$, the power per side is
$$
 \mathcal P=-d\mu/du=4r^3\Sigma(g-8\Sigma+F)(A-2r\Sigma+v)^2 .
$$
On each of 64 equal bins $[l,h]$ covering $[0,.218]$ for $\Sigma$, bound this by
$$
 4(1.82)^3 h(2.567-8l)(2.08+.0103-2\cdot1.78l)^2.
$$
All bounds are below **13.314**, so the comparison with power 16 in [the main check](bounds.py) applies. The static dominant energy cap is the same expression for $\mathcal P$ at $r=e$, $v=F=0$, with $\Sigma$ bounded by its initial value. Thus the same upper bound holds with arbitrary pauses in the static case.

## A second check using only elementary inequalities

Set $u=0$ on the launch ray. With the [common vacuum time launch](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md), the receiver starts at radius 2, with no radiation and $\mu=8$. Write $y=1/a$, $B=9/8$, $U=B^2-1$, $H_0^2=U-y^2+8y^4$, and $y_0=1/2.466$. First reception has $y_1<y_0$ because
$$
 \int_{y_0}^{1/2}\frac{dy}{H_0(B+H_0)}
 <.08548<
 \int_e^2\frac{dr}{1+r^2-8/r^2}.
$$
Both integrands decrease on their intervals. The script uses 512 rectangles, left endpoints for the first integral and right endpoints for the second.

Let $Y=a^4R$ for a perfectly absorbing receiver, $\sigma=B+Yy^4$, $H^2=\sigma^2-1-y^2+\mu y^4$, $x=\sigma+H$ and $W=x-B$. Then $du=-dy/(xH)$ and $2x\,dY=-d\mu$. Differentiation gives
$$
 \frac{dW}{d(-y)}=\frac{2(U-W^2)-y^2}{yH}.
$$
Initially $H_0(y_1)<.565$ by convexity of $H_0^2$ in $y^2$ on $[0,y_0^2]$. The derivative points down at $W=.565$, so $W<.565$. By mass balance $M=\mu+2BY\ge8B/(B+.565)$, using $\mu\ge0$. Thus
$$
 H^2\ge U-y^2+My^4\ge U-\frac{B+.565}{32B}>.467^2 .
$$
One more estimate shortens the time interval. Since $dM/du=-\mathcal P W/x$ and $\mathcal P<13.5$,
$$
 M\ge 8-\frac{13.5\cdot.565}{B+.565}\frac{y_0-y}{.467(B+.467)}.
$$
Divide $[1/6,y_0]$ into twelve equal bins $[l,h]$. Take $m$ as this lower bound at $l$, and minimize $U-t+mt^2$ for $l^2\le t\le h^2$. The square root of the minimum gives a lower bound $H_*$ in that bin. Summing $(h-l)/(H_*(B+H_*))$ bounds the elapsed outgoing time by **.29948**.

Finally write $q$ for inverse radius along a returning radial null signal. In the outgoing metric,
$$
 \frac{dq}{du}=\frac{1+q^2-\mu q^4}{2},\qquad \mu\ge8-13.5u .
$$
Every future causal direction with $du>0$ has at most this inward rate. Outgoing radial null segments decrease $q$. At any departure from the receiver after launch light arrives, $q\le y_1<y_0$. The line $Q=y_0+.475u$ stays above the signal for $0\le u\le .300$ within the active interval. Indeed set $d=13.5/.475$, $c=8+dy_0$. At a first contact the strict inequality $dq/du<Q'$ follows from
$$
 G(Q)=(c-dQ)Q^4-Q^2+.05>0 .
$$
Check only the endpoints. The derivative of $G'(Q)/Q$ is $Q(8c-15dQ)<0$, so $G$ has no interior minimum. This gives $1/q>1/(y_0+.475\cdot.300)>1.8247$.

This is a causal bound in the specified spherical background. It assumes a test signal with negligible stress. It leaves open earlier inward signals from the initial vacuum interval, later contact, and changes to the geometry from a beam carrying appreciable energy.

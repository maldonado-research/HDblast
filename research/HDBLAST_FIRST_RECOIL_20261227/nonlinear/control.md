# A fixed exterior control for the full ramp

[Coupled calculation](README.md) · [Study](../README.md) · [Force law](../force.md) · [Reproduce](control.py)

**Index 3 clears the work reserve for the entire ramp in this control. Indices 1 and 2 exhaust it.** We impose only the net energy current. The force is free to differ from the particle target. This separates two questions. Can the source maintain a positive work store? Can it also reproduce the specified recoil?

## What is held fixed

Use the [initial vacuum metric](../curvature/README.md) throughout, with $e=1.8$, $f(r)=1+r^2-8/r^2$, $B=\sqrt{f(e)}$, $r_x=f/B$ and $x=0$ at the wall. Use its proper time $t$. In each experiment one angular index $n$ carries all the flux, with the amplitude normalized over a complete multiplet in separate fields. Put $\lambda=n^2-1$ and $\mu^2=\lambda/e^2$.

From the [shell prescription](../force.md), take $w=\sin^2(5\pi t)$ up to $0.1$, then $w=1$. Thus with $s=\min(t,0.1)$ use $\xi=t-s/2-\sin(10\pi s)/(20\pi)$, $\Sigma=g/[8+(g/\Sigma_i-8)\exp(g\xi)]$, $J_0=\Sigma(g-8\Sigma)$ and $J=wJ_0$. Take $L=v-F$ from the exterior and impose the positive branch
$$
 R=\sqrt{L^2+4J},\qquad v=(R+L)/2,\qquad F=(R-L)/2.
$$
This gives $vF=J$. For wall trace $p(t)=\psi(t,0)$ set
$$
 P=J+\tfrac12(L^2-\mu^2 p^2),\qquad
 V=K(J_0-P),\qquad K=\frac{e}{6(A-2e\Sigma)}.
$$
We allow no internal radiation or other support stress. The evolving $K$ is used only to translate the calculated force into a required work store. Holding the metric fixed during emission violates the mixed Einstein equation. This control tests the scalar response, without establishing a solution of the junction problem. It assigns no cost to a device implementing the boundary condition.

## A continuous test through $T=0.1$

For $n=1,2,3$, set $u=t-x$, $z=t+x$, $Y=(r/e)^{3/2}\psi$ and
$$
 U(x)=\frac{f}{B^2}\left(\frac{\lambda}{r^2}+\frac{3 f'}{2r}+\frac{3 f}{4r^2}\right),
 \qquad C=\frac{3B}{2e}.
$$
Here $U$ denotes a wave potential. In the triangle $0\le u\le z\le T$ one has $x\le0.05$, hence $r<1.9$ since $f(1.9)/B<2$. Thus $5<U<M=11.3$ and $C<1.11$. Also $U$ increases with $x$. The terms $f/r^2$, $f/r$ and $ff'/r=2(1+r^2+8/r^4-64/r^6)$ increase on this radial range.

The rescaled wave equation is $4Y_{uz}=-UY$. Empty initial data give
$$
 Y(u,z)=p(u)-\tfrac14\int_u^z db\int_0^u U((b-a)/2)Y(a,b)\,da,\qquad
 -L(t)=C p(t)+\tfrac12\int_0^t U((t-a)/2)Y(a,t)\,da .
$$
The integral operator in the first equation has sup norm at most $\delta=MT^2/16<0.008$ because $u(z-u)\le T^2/4$. For any continuous trace vanishing initially this determines $Y$ uniquely. The map taking $p$ to the time integral of the resulting $v$ contracts with constant at most $T[C+MT/(2(1-\delta))]<0.17$ since $v$ is 1-Lipschitz in $L$. Its fixed point is nonnegative and nondecreasing. On every subtriangle restricted to first coordinate at most $u$, the correction to $p(u)$ at $(u,z)$ is at most $\delta p(u)/(1-\delta)$ in magnitude. Hence $Y\ge0$, and the integral then gives $Y(u,z)\le p(u)$.

The shell bounds used below are $0.189<J_0<0.205$, $0.2<K<0.226$ and $\Sigma>0.181$. Indeed $J_0\le g^2/32$ bounds the density loss, and $16\Sigma>g$ makes $J_0$ nondecreasing. The code checks these constants by rational inequalities.

* Since $0\le -L\le(C+MT/2)p$, one has $v\le\sqrt J\le7.12t$, whence $p\le7.12t^2/2$. The chord $\sin(5\pi t)\ge10t$ then gives $v\ge\sqrt J-|L|/2\ge4t$. In particular $p\ge2t^2$.
* For $t>0$, dividing the integral for $-L$ by $p(t)$ yields $C\le-L/p\le C+7.12Mt/24<1.45$. At index 3 this gives $J-P\ge(8/e^2-1.45^2)p^2/2$. Up to $t=0.09$, $1-w\ge0.01$, so $V\ge KJ_0(1-w)>9\times10^{-6}$. From $0.09$ through $0.1$ use $V\ge K(J-P)>9\times10^{-6}$. Throughout, $V\le K(J_0+\mu^2p^2/2)<0.047<\Sigma/2$. The reserve floor is $5\times10^{-6}$.
* At indices 1 and 2, $C^2>\mu^2$, giving $V(0.1)<0$. The excess force $P-J$ strictly increases for $t>0$. To see this, the derivative of the integral in $-L$ before the factor $1/2$ is at least $[U(0)-M^2t^2/8]p(t)>0$ by $U_x\ge0$ and $Y_z(a,t)\ge-Ma p(t)/4$. Thus $(-L)'\ge Cv$ and $(-L)(-L)'-\mu^2pv>0$. Meanwhile $J_0(1-w)$ strictly decreases on the open ramp since $(\log J_0)'=(16\Sigma-g)w<w$ and $w'/(1-w)=10\pi\sqrt{w/(1-w)}>w$. Since $K$ decreases, both the positive reserve threshold and zero are crossed exactly once.

## Numerical timing

Run **python3 -IB control.py** with NumPy and SciPy. The first solver marches the unscaled field in the two null directions with trapezoidal steps $h$ and solves the wall condition at the same time level. With $d=h/4$, the incoming characteristic and trace update give a known right side for $(1+2d^2\mu^2)v-(1-2d C)F$. Together with $vF=J$ this gives the positive algebraic root. The code checks the current at each time, its integral against the surface density loss, and the two expressions for the force.

| Index | First reserve crossing | First zero | $V(0.1)$ | $1-P/J$ at 0.1 |
|---|---:|---:|---:|---:|
| 1 | 0.096718914 | 0.096787812 | −0.0001219240 | −0.00283402 |
| 2 | 0.097819201 | 0.097925883 | −0.0000493501 | −0.00114710 |
| 3 | None through ramp | None through ramp | +0.0000713533 | +0.00165855 |

These times come from cubic spline roots. Across 240, 480, 960, 1920 and 3840 steps to $0.12$ the largest change of any crossing on the last doubling was $2.1\times10^{-10}$ or less. The finest sampled minimum for index 3 on the ramp was $7.1279\times10^{-5}$, above the analytical floor. A second solver integrates the rescaled equation in $z$ by repeated trapezoidal integration in $u$ and an implicit wall update. Maximum absolute differences in $V$ between the two solvers across indices 1 to 3 were $3.74\times10^{-10}$, $9.35\times10^{-11}$ and $2.34\times10^{-11}$ on the first three grids. These comparisons measure numerical agreement, with both codes using the same assumed geometry and current.

The script also samples indices 4, 8, 16, 32, 64, 128 and 256. These clear the reserve at the grid points tested. The continuous estimates above cover only indices 1 to 3 and end at $0.1$. Even index 3 misses the particle force. Its fractional deficit at $0.1$ exceeds the target of about $0.000486$. A positive inferred work store alone establishes neither a thermal source nor a viable receiver.

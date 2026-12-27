# A scalar source that changes pressure as it radiates

[Study](../README.md) · [Fixed target](../force.md) · [Exact geometry](geometry.py) · [Rational bounds](bounds.py) · [Evolution](bondi.py) · [Frozen control](control.md)

**A change of surface pressure permits a coupled five-dimensional Einstein–scalar launch through the entire ramp.** Keep the earlier mass loss and the requirement $V\ge5\times10^{-6}$ on stored work. Use one complete angular multiplet with a common real amplitude, no internal radiation inventory and an ideal boundary drive. The first two indices fail the reserve by the end of the ramp. Index 3 succeeds on the whole interval. This compares three single-multiplet experiments. Mixtures, different initial fields or additional surface stresses change the question.

This construction trades the old normal force for a dynamical one. It specifies how the field should be driven. It does not derive a material capable of driving that field from heat, or show how the receiver absorbs it.

## Coupled equations on outgoing null slices

Use [the same source](../force.md) at $e=1.8$, time $0\le u\le0.1$ equal to proper age on the surface, and the same $\Sigma,J=J_{\rm tar},J_0,K,b_e,w$. Here $u$ labels outgoing null slices away from the shell. Write
$$
 ds^2=-a^2h\,du^2-2a\,du\,dr+r^2d\Omega_3^2,\qquad
 h=1+r^2-m/r^2,\qquad H=ah .
$$
At $r=e$ set $a_e=1/b_e$, $m_e=e^2(1+e^2-b_e^2)$. Initially $m=8$ and the exterior scalar vanishes. Retain the wedge $e\le r\le R(u)$ inside the ingoing ray $R'=-H(u,R)/2$ from $R(0)=2$. This avoids any prescription for returns from farther out. A receiver outside this wedge would require continuing the solution.

For one index $n$ take all $n^2$ real orthonormal spherical harmonics of degree $n-1$ with respect to the uniform probability measure on the unit three-sphere. Divide by $n$ and multiply each by $\psi(u,r)$ in its own scalar field. By rotational invariance the sum of the squared angular factors is one, the sum of products with their first derivatives vanishes, and the summed angular gradient tensor is $\lambda\gamma_{ij}/3$ for $\lambda=n^2-1$ and unit sphere metric $\gamma$. Its trace follows by applying the Laplacian to the constant sum of squares. Thus the stress is spherical exactly.

Trace reversal of $G_{ab}-6g_{ab}=6T_{ab}$ and the free wave equation give
$$
 \frac{a_r}{a}=2r\psi_r^2,\qquad m_r=2r^3(h\psi_r^2+\lambda\psi^2/r^2),
 \qquad m_u=4r^3(h\psi_r-\psi_u/a)\psi_u .
$$
Define $Y=(r/e)^{3/2}\psi$, $p=Y_r$ and $W=Y(u,e)$. Then
$$
 Y=W+\int_e^r p\,dr,\qquad
 2p_u=H p_r+H_r p-\mathcal U Y,\qquad
 \mathcal U=\frac{3H_r}{2r}+\frac{3H}{4r^2}+\frac{a\lambda}{r^2},\quad
 H_r=a(2r+2m/r^3-2\lambda\psi^2/r).
$$
The radial derivatives here are at fixed null time. The cancellation of $\psi_r^2$ in $H_r$ is useful for regularity. With the two radial constraints and the wave equation, the residual of the $m_u$ equation multiplied by $a$ is constant in $r$. Imposing it at the shell suffices. [The symbolic check](geometry.py) also verifies the remaining mixed equation directly from the full metric.

## Power control and normal support

At the surface the outward unit normal is $-\partial_u+b_e\partial_r$. Let $L=b_e(p(u,e)-3W/(2e))$. The field velocity and negative normal derivative are $v=W'$ and $F=v-L$. Impose
$$
 W'=\frac{L+\sqrt{L^2+4J}}{2},\qquad W(0)=0 .
$$
This picks the positive branch. It gives $vF=J$ and $m_e'=-4e^3b_eJ$ exactly. The normal load and the work store required by the junction are
$$
 P=J+\frac{L^2-\lambda W^2/e^2}{2},\qquad
 V=K\left[J_0(1-w)+\frac{\lambda W^2/e^2-L^2}{2}\right] .
$$
Use $U=\Sigma-V$, $p_e=\Sigma-2V$. There is no surface area work. The internal balance requires $U'=-J-V'$ and assumes freely reversible exchange with the work store. No external support force or independent flux through the core is added. The scalar lives in the exterior with boundary data supplied at the shell. We impose no continuation of a nonzero trace to a free scalar in the vacuum core. This is a feedback rule at the inner boundary, with no guarantee of spatially local implementation of the full multiplet or an actuator with negligible energy and stress.

## Existence and bounds through the ramp

The following estimates are for $\lambda=0,3,8$. [Rational arithmetic](bounds.py) checks the constants. From $\xi\le0.05$ and the surface formula,
$$
 .192<\Sigma<.20234,\quad 1.33<b_e<1.37,\quad
 .189<J_0<.20,\quad .218<K<.226,\quad 7.6<m_e\le8.
$$

**Continuation argument.** For convenience solve first on $[e,2]$, with auxiliary incoming value $p(u,2)=0$ and $p(0,r)=0$. The wedge above is independent of the auxiliary data, since $p$ travels inward with speed $-H/2$ and every radial integral uses only smaller radii. Assume for a bootstrap $|W|\le.04$, $|p|\le.025$. Then $|Y|\le.045$, $|\psi_r|\le.063$, $0<a<.76$. While $h>0$ the mass is nondecreasing in $r$ and $h\le5$, so
$$
 m\le8+16(2-e)(5(.063)^2+8(.045)^2/e^2)<8.08.
$$
This keeps $h>1.7$ and rules out a first zero. In particular $0<H<2.5$, $0<H_r<5.2$, $0<\mathcal U<7$ and $R\ge2-1.25u>e$.

For precision about local solvability, take continuous $W,p$ on a short time slab with the prescribed starting values and bounded spatial Lipschitz constant for $p$. The radial equations define $Y,a,H$ by integration, using
$$
 (r^2H)_r=a(2r+4r^3-2\lambda r\psi^2).
$$
On the stated bounded set these maps, $H_r$, $\mathcal U$ and the right side of the $W$ equation are Lipschitz in the uniform norm of $(W,p)$. For the square root use the Euclidean norm of $(L,2\sqrt J)$. Spatial Lipschitz constants of $H,H_r,\mathcal U,Y$ are bounded independently of $p_r$ by the displayed equations.

Iterate by integrating the $W$ equation with old data and solving the linear transport equation for new $p$ with old coefficients and forcing $-\mathcal U Y/2$. Along a characteristic the integrating factor is bounded by $\exp(2.6\Delta u)$. Two backward curves with common endpoint differ by at most a constant times $\Delta u$ times the input difference, by the Lipschitz speed bound. Their boundary hitting times have the same estimate since $H$ is bounded away from zero. If one hits the initial slice and one the side, compatible corner data and the spatial Lipschitz bound give the same estimate for the starting values. Integrating the remaining Lipschitz terms therefore gives a contraction for sufficiently short slabs. Spatial differences of the integral formula for $p$ are bounded by the starting Lipschitz constant times $1+O(\Delta u)$ plus $O(\Delta u)$ on curves reaching the initial slice. On curves hitting the side there is also a bounded term from the variable hitting time. Split across the separating characteristic for mixed pairs. Taking a fixed larger Lipschitz bound and a short slab gives an invariant closed set about data strictly inside the bootstrap bounds.

The resulting solution continues as long as the bootstrap stays strict. Indeed along characteristics $p_r$ has a linear equation with coefficient $H_r$ and bounded forcing $(H_{rr}p-(\mathcal UY)_r)/2$, with incoming value $\mathcal UY/H$ where $p=0$ on the side. These bounds follow also by spatial differences and are uniform on the finite interval. Thus its Lipschitz norm cannot blow up. Integrating the transport equation gives $2Y_u=2W'+Hp-H_ep(u,e)-\int_e^r\mathcal UY\,dr$. This supplies the derivatives needed for the constraints, with identities understood almost everywhere for Lipschitz data. On the physical wedge the initially smooth radial data can equally be differentiated along the incoming curves. The front at $u=0$ joins vacuum with vanishing field and first derivatives.

**Closing the estimates.** In all suprema below include all earlier times. Since $W$ is nondecreasing and $p$ begins at zero on the initial or incoming boundary,
$$
 \sup|p|\le 3.5 u\exp(2.6u)\sup|Y|\le .455\sup|Y|,\qquad
 |Y-W|\le .091\sup|Y|.
$$
Apply the same bounds at each current time to get $\sup|Y|\le W/(1-.091)$ and hence $Y\ge0$. The forcing now gives $p\le0$, $Y\le W$, $L\le0$, $0\le v\le\sqrt J\le7.1u$ and $W\le3.55u^2$. Using the linear chord bound for $\exp(2.6(u-s))$ in $u-s$ gives
$$
 |p|\le3.5(3.55)\int_0^u e^{2.6(u-s)}s^2ds
 \le 3.5(3.55)\frac{u^3}{3}\left(1+\frac{.26\exp(.26)}4\right)<4.5u^3
$$
for $u>0$. Both bootstrap bounds improve strictly. Also $|L|\le4.67u^2$, so $v\ge\sqrt J-|L|/2\ge4u$ by the sine chord bound, and $W\ge2u^2$. Thus
$$
 1.10 < \frac{3b_e}{2e}\le\frac{|L|}{W}
 \le1.37\left(\frac{3}{2e}+\frac{4.5u}{2}\right)<1.46\qquad (u>0).
$$

**Reserve test.** For $n=1,2$, $\lambda/e^2<1.10^2$. At $u=0.1$ the first term in $V$ vanishes and the second is negative. Continuity forces loss of the positive reserve earlier. The mathematical solution past the first violation is a diagnostic only. For $n=3$, $\lambda/e^2>1.46^2$. Through $u=0.099$ the first term alone exceeds $10^{-5}$ using $1-w\ge\sin^2(.005\pi)$. From 0.099 to 0.1 the second alone exceeds $1.4\times10^{-5}$ using $W\ge2u^2$. In particular $V>9\times10^{-6}$ throughout and $V\le.226(.20+4(.04)^2/e^2)<\Sigma/2$. Both stores are positive and the total shell pressure obeys $0<p_e<\Sigma$. This is sufficient for the stated material inequalities. It does not enforce the former oblique-particle pressure.

## Direct numerical check

[Evolve](bondi.py) on $x=(r-e)/(R-e)$, $0\le x\le1$, with transport coefficient $(H-xH_R)/(2(R-e))$ multiplying $p_x$ on the right. It vanishes at $x=1$. Use inward second-order differences with a first-order difference next to that endpoint, radial trapezoid integration after removing the vacuum term from $r^2 H$, and fourth-order Runge–Kutta with twice as many time steps as spatial cells. A separately integrated mass at $R$ obeys
$$
 \frac{dm_R}{du}=-\frac{4R^3}{a_R}\left(\frac{d\psi_R}{du}\right)^2-H_R\lambda R\psi_R^2 .
$$
This counts energy leaving the computed domain across a moving null section. The section measures a local flux. Permanent escape and detection are separate questions. The maximum absolute difference from the radial mass reconstruction falls below $2\times10^{-11}$ on 512 cells. The changes of final $V$ decrease by about four on each doubling from 64 to 512 cells.

| Index $n$ | Degree | $10^6 V(0.1)$ with gravity | $10^6 V(0.1)$ frozen exterior | Reserve through ramp |
|---:|---:|---:|---:|---|
| 1 | 0 | −127.809 | −121.924 | Fails |
| 2 | 1 | −55.391 | −49.350 | Fails |
| 3 | 2 | 65.050 | 71.353 | Passes |

The frozen column uses the same current and pressure diagnostic with the field evolving on the initial vacuum exterior. [A second solver](control.md) uses different coordinates and quadrature for this comparison. With gravity, the change in $V$ at the third index is about $-6.30\times10^{-6}$, larger in magnitude than the reserve threshold itself. Its smallest sampled $V$ is about $6.501\times10^{-5}$. The analytic inequalities above decide the signs over continuous time.

The new solution covers only the opening ramp and the near-source wedge. The [later numerical test](later.md) finds reserve loss for index 3. The [thermal test](supply.md) rules out a passive feed restricted to the same degree. Transport to a moving receiver remains open.

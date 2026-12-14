# How fast can a finite-time ratio drift?

The [leading signal](signal.md) refers to the front. Is a measurement shortly after the front just as good? Here is a soluble stress test using the [flat Neumann slab](controls.md). It shows why we need an error estimate even before the next image arrives. The two planes in this control are distinct and static. The cosmological shell is a different boundary problem.

## A tensor calculation before the next image

Use the same normalized transverse seed $P$, Cotton operator $C$, symmetrized curl $K$ and positive orientation as in [the source construction](signal.md). On the lower plane impose a unit spatial point with temporal powers $f_6 C$ and $f_7 KC$ as before. Observe the upper plane at tangential displacement $(B,0,0)$ with $B>0$ and normal distance $d>0$. Write
$$
 r^2=B^2+d^2,\quad b=B/r,\quad \mu=d/r,\quad
 u=(t-r)/r,\quad \mathcal D=r^{-1}\partial_r
$$
at fixed $t$. We restrict to $0<u<\sqrt{1+8\mu^2}-1$ and leave the temporal powers unchanged through $t-r$. Then only the first image contributes. Let $F_m$ be its scalar response to $f_m$, including both Neumann factors. Overall junction and source normalizations cancel in the quotient.

The flat linearized Ricci tensor on $P F$ is
$$
 R'_{ij}=\tfrac12(P_{aj}\partial_i\partial_a+P_{ai}\partial_j\partial_a-P_{ij}\nabla^2)F,\qquad
 R'=P_{ij}\partial_i\partial_j F ,
$$
where all spatial derivatives here are **tangential** to the plane. Curling the Schouten tensor and contracting on the axis gives
$$
 X_\times:C(P F_6)=-\tfrac12(B^3\mathcal D^3+4B\mathcal D^2)F_6 .
$$
Indeed the trace drops out, the antisymmetric contraction kills one Ricci gradient, and the remainder is $-\partial_1(\partial_1^2+\mathcal D)F_6/2$ on the positive axis. Curling a second time, use $\partial^i(R'_{ij}-\delta_{ij}R'/4)=\partial_jR'/4$ and $P^2=\operatorname{diag}(0,1/2,1/2)$. The contracted operator is
$$
 \tfrac14(P_{ij}\partial_i\partial_j)^2
 - (P^2)_{ij}\partial_i\partial_j\nabla^2+\tfrac12\nabla^4 .
$$
On the axis $\nabla^4 F=(B^4\mathcal D^4+10 B^2\mathcal D^3+15\mathcal D^2)F$, giving
$$
 P:KC(P F_7)=\tfrac12(B^4\mathcal D^4+8B^2\mathcal D^3+6\mathcal D^2)F_7 .
$$
The opposite projections vanish by symmetry. The lower derivative terms survive at finite time.

## Retaining the tail

In the retarded convolution differentiate the distribution $(s^2-r^2)_+^{-3/2}$ radially $k$ times with $\mathcal D$. This supplies $3\cdot5\cdots(2k+1)$ and lowers the exponent to $-3/2-k$. Substitute $s=r+(t-r)v$ in the convolution with $(t-s)^m/m!$. Expand $(1+uv/2)^{-3/2-k}$ and use the beta integral continued to the finite part at $v=0$. For the small $u$ used here,
$$
 \mathcal D^k F_m =
 \frac{(-1)^k(t-r)^{m-1/2-k}}{\sqrt2\,\pi^{3/2}r^{3/2+k}\Gamma(m+1/2-k)}
 H_{m,k}(u),\qquad
 H_{m,k}={}_2F_1\left(k+\tfrac32,-k-\tfrac12;m+\tfrac12-k;-u/2\right).
$$
For example the first coefficient after one in this series is $(k+3/2)(k+1/2)/[2(m+1/2-k)]$. Combining the two tensor components with $z=u/b^2$ gives
$$
 \frac{H_+/H_\times}{b}
 =
 \frac{H_{7,4}-16 z H_{7,3}/7+8 z^2 H_{7,2}/21}
 {H_{6,3}-8 z H_{6,2}/7}
 =1+\frac{9-8/b^2}{7}u+O(u^2).
$$
This is a time sample of the specified spatial point response. A finite spatial profile, a finite receiver window or extrapolation to the leading coefficient gives a different estimator.

## Numerical check

Choose $\mu=0.0002$ to test a very shallow ray. The next image enters at $u=\sqrt{1+8\mu^2}-1$, just below $1.6\times10^{-7}$. Both samples precede it.

| Scaled time past the front $u$ | Relative shift $10^6[(H_+/H_\times)/b-1]$ in ppm |
| ---: | ---: |
| $1.0\times10^{-7}$ | 0.014285710553 to 0.014285710554 |
| $1.5\times10^{-7}$ | 0.021428566459 to 0.021428566460 |

The [replay](replay.cjs) uses terms through degree five. For every $H_{m,k}$ above, the ratio of successive absolute terms at index $j$ is bounded by
$$
 \frac{u}{2}\frac{j+k+3/2}{j+m+1/2-k}\frac{|j-k-1/2|}{j+1}
 \le \frac{u}{2}\frac{5.5}{3.5}4.5 <4\times10^{-6}
$$
for $u<10^{-6}$. The omitted series is smaller than $10^{-30}$. The code widens by $10^{-24}$ on each side in addition to rounding each operation outwards.

The second **single-receiver** drift is larger in magnitude than the 0.020 ppm target for the **paired** quantity. That comparison sets a scale. Common drift could cancel, differential drift could add, and the evolving shell could produce either larger or smaller corrections. These numbers do not bound the error on that shell.

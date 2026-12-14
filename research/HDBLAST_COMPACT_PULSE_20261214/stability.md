# Stability when the angle and time grids are refined together

The local angular stencil keeps its dependence on the source within a finite cone. That cone need not equal the physical light cone. The calculation below gives a second, independent property. With a strict Courant margin and sufficiently smooth, compatible data, the error in the shell readout decreases as $O(h^2)$ when the temporal and angular steps shrink in a fixed ratio. The proof works with variable coefficients and includes the moving-shell boundary term.

The result concerns the linear evolution for a **fixed smooth pulse** in exact arithmetic. Its constants need not remain bounded as a pulse becomes narrower or an observation angle tends to a pole. It gives no relative error estimate at a zero of a polarization and no bound on a measured arrival time without further assumptions.

## Evolution and grid

Write $x=ih$, $z=jh$, $0\le i\le j\le M$, $h=L/M$, $L=5/47$ and $t=(x+z)/2$. Here $M$ counts steps. Use $\mathfrak m(x)$ for the bulk mass. For a rotationally symmetric scalar $F$, put $W=r^{3/2}\sin\chi\,F$. With the [previous radial equation and normalization](../HDBLAST_ANGULAR_RESOLUTION_20261214/waves.md), the identity $\sin\chi\,\Delta_{S^3}F=(\partial_\chi^2+1)(\sin\chi\,F)$ gives

$$
 W_{xz}=\tfrac14(J W_{\chi\chi}-V W),\qquad
 J=\Omega^2/r^2,\qquad
 V=\Omega^2\left(\tfrac{15}4-\tfrac{1}{4r^2}+\tfrac{9\mathfrak m}{4r^4}\right).
$$

The data are quiet on $x=0$. On $x=z$ use $W_z-W_x=-S-cW$ where $c$ depends only on shell time. The drive $S$ includes all source and rescaling factors. The angular step is $d=\Delta\chi$. Work on an infinite line with the required parity at the source pole, over a time interval short enough to exclude waves from the opposite pole. Equivalently one can use a periodic extension with sufficiently distant copies. The proof allows a shifted lattice $\chi_k=\chi_{\rm rec}+kd$.

Use the centered second difference $\delta_d^2$ and define $A_{ij}=I+h^2(J_{ij}\delta_d^2-V_{ij})/8$. For a diamond let $N=W_{ij}$, $P=W_{i-1,j-1}$ and let the side values be $E=W_{i-1,j}$ and $B=W_{i,j-1}$. Subscripts on coefficients refer to the corresponding vertices. The updates under study are

$$
\begin{aligned}
 N+P&=A_E E+A_B B &&(i<j),\\
 N+P&=2 A_E E+\tfrac h2(S_N+S_P+c_N N+c_P P) &&(i=j).
\end{aligned}
$$

The shell update requires $1-hc_N/2>0$, which holds for sufficiently small $h$ and bounded $c$.

Every side update advances $t$ by $h/2$ and moves at most one angular step. From an initially quiet field, a drive supported in $|\chi|\le\rho$ gives zero grid response at $|\chi|>\rho+2dt/h$. This follows by induction including the shell update. At $d/h=100/199$ the maximum numerical speed is $200/199$ in these coordinates. Exact zeros beyond this cone do not establish quietness in the gap between the physical and numerical cones.

## Courant margin

The coefficients are independent of angle. Take the discrete Fourier transform in angle, using Parseval with the norm $\|u\|_d^2=d\sum_k|u_k|^2$. For lattice frequency $\xi$ let

$$
 \kappa^2=4d^{-2}\sin^2(\xi d/2),\qquad
 a=1-\tfrac18 h^2(V+J\kappa^2).
$$

Here $a$ denotes the multiplier of $A$, distinct from the shell radius $a_s$. Assume $J$ is bounded above and below by positive constants, $V\ge0$ is bounded, and all adjacent coefficient changes in $x,z$ and shell changes in $c$ are $O(h)$. Use $d\asymp h$ and require a grid-independent $\delta>0$ such that

$$
 1+a\ \ge\ 2-\tfrac18 h^2(V+4J/d^2)\ \ge\ \delta.
$$

For example, $J\le1.004$, $V\le84$, $h\le (5/47)/500$ and $d/h=100/199$ give $1+a>0.012$. These are sufficient conditions. For the [optical geometry](../HDBLAST_ECHO_GEOMETRY_20261213/optimum.md) the bounds can also be checked analytically if the shell windows hold on the entire interval and the metric continues through the characteristic triangle. In inverse radius $1/r=1/a_s+B_s y$ the outgoing coordinate satisfies $y_x=-G/2$, $y(z,z)=0$, $J=2y_z$ and $J_x=-(G_y/2)J$, $J(z,z)=1$. With $0<A_{\rm opt}<.034$, $G\le1+2(.034)y$ gives

$$
 0\le y\le \frac{\exp(.034L)-1}{.068}<.054.
$$

Use $4.56<a_s<4.65$, $1<B_s<1.03$, $9.4<\mathfrak m<9.5$. Then $3.6<r<4.65$ and

$$
 \frac{G_y}2=A_{\rm opt}+y\left[1-\mathfrak m
 (6/a_s^2+6B_s y/a_s+2B_s^2y^2)\right]\in(-.135,.034).
$$

It follows that $.985<J<1.004$ and $0<V<84$. This argument assumes the stated bounds. A numerical background can instead check the grid coefficients directly.

## A moving energy balance

All variables below are errors for a Fourier component, with exact samples minus numerical values. Write $R$ for the residual in an interior update and $b_j$ for the shell residual. Thus $N+P=a_E E+a_B B+R$ inside. At the shell the prescribed drive cancels in the error equation, leaving $N+P=2a_E E+h(c_NN+c_PP)/2+b_j$.

For real $a$ put

$$
 q_a(v,w)=|v|^2+|w|^2-2a\operatorname{Re}(\bar v w).
$$

The diamond gives the exact identity

$$
 q_{a_E}(N,E)+q_{a_B}(N,B)-q_{a_E}(P,E)-q_{a_B}(P,B)
 =2\operatorname{Re}[(\bar N-\bar P)R].
$$

This holds even when the side coefficients differ. At the shell, the corresponding single-edge identity is

$$
\begin{aligned}
 q_{a_E}(N,E)-q_{a_E}(P,E)
 &=\tfrac h2(c_N |N|^2-c_P |P|^2)
 +\tfrac h2(c_P-c_N)\operatorname{Re}(\bar N P)\\
 &\quad+\operatorname{Re}[(\bar N-\bar P)b_j].
\end{aligned}
$$

To control the first term without a sign restriction on $c$, add $\mu^2 h^2(|v|^2+|w|^2)$ to each $q_a$ and call the result $Q_a$. Choose a constant $\mu>(1+\sup|c|)/\sqrt{\delta}$. The decomposition

$$
 q_a(v,w)=\tfrac{1+a}2|v-w|^2+\tfrac{1-a}2|v+w|^2
$$

implies $Q_a\ge\delta |v-w|^2/2$ and, by the arithmetic-geometric mean inequality,

$$
 Q_a(v,w)\ge\mu h\sqrt{\delta}\,\big||v|^2-|w|^2\big|.
$$

Now arrange the grid in layers $n=i+j$ and radial indices $l=j-i$. For the proof alone extend the error recurrence through $i+j=2M$ with $j>M$ allowed. Freeze the coefficients at $j=M$ in the extra region, set extra residuals to zero and continue quiet data at $i=0$. No value at $j\le M$ depends on the extra region because each update uses only the same or a smaller $j$.

Between layers $n$ and $n+1$ use the chain $v_l$ at radial index $l$, $0\le l\le n+1$. Its layer is $n$ if $l\equiv n\bmod 2$ and $n+1$ otherwise. It starts on the shell and ends at a quiet point. Define $E_n$ as the sum over consecutive edges of $Q_a(v_l,v_{l+1})$ with the coefficient at the layer-$n$ endpoint, integrated over angular frequencies with Parseval normalization. By telescoping to the quiet endpoint, $h\|v_l\|_d^2\le E_n/(\mu\sqrt\delta)$ for every radial position. In this norm $v_l$ denotes the corresponding lattice field. Define the corrected energy

$$
 H_n=E_n-\tfrac h2 c_{\rm shell}\|v_0\|_d^2 .
$$

The trace inequality gives $E_n/2\le H_n\le3E_n/2$. The shell term changes precisely on the steps that update the shell.

On a step from the chain $n-1$ to chain $n$, each updated vertex uses one or two incoming edges and supplies the corresponding outgoing edges. The extra edge at the outer end connects two quiet points. Summing the identities therefore gives, with a constant $C$ uniform in the grid and frequency,

$$
 H_n-H_{n-1}\le C h(H_n+H_{n-1})+\mathcal R_n+\mathcal B_n ,
$$

where $\mathcal R_n$ and $\mathcal B_n$ are the signed interior and boundary residual work terms from the two identities. The following estimates account for every change to the balance.

* An incoming edge must switch its coefficient from the layer-$(n-1)$ endpoint to the layer-$n$ endpoint. If these multipliers are $a,a'$, then $|a'-a|\le C h^3(1+\kappa^2)\le C h[(1-a)+h^2]$. The last step uses the positive lower bound on $J$. Since $1-a\le2$, $1+a\ge\delta$ and $q_a\ge(1-|a|)(|v|^2+|w|^2)$, the switch costs at most $C h Q_a$ per edge.
* The added mass changes by $\mu^2h^2(|N|^2-|P|^2)$ for each side. Bound $|N-P|$ by $|N-E|+|E-P|$ for side $E$, and use the identical estimate for side $B$. The gradient and mass terms in $Q$ then bound the change by $C h$ times the sum of incoming and outgoing edge energies.
* The signed shell term cancels the difference of the two $c|v_0|^2$ terms. The remaining coefficient difference is $O(h)$ and its contribution is at most $C h^2\|N\|_d\|P\|_d\le C h(E_n+E_{n-1})$.

## Residuals and order of accuracy

Suppose the exact solution is regular enough for the following consistency bounds in $\|\cdot\|_d$,

$$
 \|R\|_d=O(h^4),\qquad
 \max_j\|b_j\|_d+\sum_{j=1}^{M-1}\|b_{j+1}-b_j\|_d=O(h^3).
$$

Here is one sufficient set of assumptions. Use exact coefficient and source samples, smooth data of bounded angular support, bounded derivatives through order four in angle, two bounded $x,z$ derivatives of $(V-J\partial_\chi^2)W$, and three bounded derivatives along the shell of $S+cW$. Require the mixed derivatives appearing in these bounds to extend continuously through the initial corner. The diamond integrates the wave equation using opposite side vertices whose average is exact on linear functions, giving $O(h^4)$ quadrature error. The centered angular difference adds $O(h^2 d^2)$. At the shell the exact triangle relation has the form

$$
 W_{jj}+W_{j-1,j-1}
 =2W_{j-1,j}+\int_{(j-1)h}^{jh}(S+cW)\,dx
 -2\int_{(j-1)h\le x\le z\le jh}\tfrac14(V-J\partial_\chi^2)W\,dx\,dz .
$$

The triangle uses a single off-diagonal vertex to approximate its area integral, and the shell integral uses the trapezoid. Both errors are $O(h^3)$. Translating by one step along the diagonal changes each by $O(h^4)$ by the same quadrature bounds applied to the translated differences. The angular difference contributes $O(h^2 d^2)$ per step, already small enough in total variation. The estimates extend to approximate inputs whenever their additional residuals satisfy the same bounds. In particular, convergence of the wave scheme with prescribed smooth geometry does not bound errors in the computed background history.

Put $H_*=\max_n H_n$ on this finite interval. There are $O(h^{-2})$ diamonds. The sum over all interior updates of $\|N-P\|_d^2$ is at most $C H_*/h$ by the edge gradient bound and the $O(h^{-1})$ layers. Cauchy–Schwarz thus bounds the cumulative absolute interior work through any step by $C h^{5/2}\sqrt{H_*}$. For the shell let $w_j$ be the shell error. Summation by parts through any shell step $m$ gives

$$
 \sum_{j=1}^m\langle w_j-w_{j-1},b_j\rangle_d
 =\langle w_m,b_m\rangle_d
 +\sum_{j=1}^{m-1}\langle w_j,b_j-b_{j+1}\rangle_d,
$$

where $w_0=0$ and the real inner product is taken. The trace bound gives the same $C h^{5/2}\sqrt{H_*}$ estimate. With only a pointwise $O(h^3)$ boundary residual and no variation control, the direct work estimate would give a weaker rate.

Since $H_0=0$, summation and the discrete Gronwall inequality for sufficiently small $h$ give

$$
 H_n\le Ch\sum_{p=0}^n H_p+C h^{5/2}\sqrt{H_*},
 \qquad H_*\le C_L h^{5/2}\sqrt{H_*}.
$$

Thus $H_*=O(h^5)$ and the trace inequality yields $\max_j\|w_j\|_d=O(h^2)$.

## Polarizations and the Green column

Each $\partial_\chi^p W$, $0\le p\le4$, obeys the same evolution with the differentiated drive. Extend the original $W$ oddly across $\chi=0$. Even derivative orders retain odd parity, and odd derivative orders have even parity. The stencil commutes with translation and reflection. At fixed time its response to a separable source history can be obtained by convolving the even response to a single angular grid site with the angular samples of the smooth drive. This is an exact identity of the discrete equations on the line, including for the shifted receiver lattices. Linearity allows the angular input to be differentiated analytically before it is sampled. The convergence result applies to the resulting smooth-source solutions. The isolated grid impulse used to compute the Green column has no uniform smoothness as the mesh is refined.

For pointwise convergence require the same residual estimates after one additional angular first difference for each evolved field. One extra bounded angular derivative in the smoothness hypotheses suffices, including the mixed derivatives. The forward difference $\nabla_d$ commutes with the evolution. Hence both $\|w_j\|_d$ and $\|\nabla_d w_j\|_d$ are $O(h^2)$ for each such field. Telescoping the squared magnitude to a quiet angular endpoint gives

$$
 \|w_j\|_\infty^2\le2\|w_j\|_d\|\nabla_d w_j\|_d .
$$

Reading out $F=W/(r^{3/2}\sin\chi)$ and applying the [local polarization operators](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md) uses bounded linear combinations of these fields at fixed receivers strictly between the poles with radius bounded away from zero. The resulting absolute errors are $O(h^2)$. The estimate is asymptotic and its constants depend on the pulse and on the receiver angles. Subtraction of large contributions to obtain a small signal can still cause severe loss of precision.

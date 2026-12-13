# Bounding the current while the field grows

The earlier [coupled calculation](../HDBLAST_AFTER_CONTACT_20261213/history.md) compared the spinors to their contact frequencies. A tiny change of frequency can accumulate a large phase over a long interval. Here we keep the **whole phase**. We center each momentum integral at the stationary point of its own time-averaged frequency. This still lets us bound the oscillations by one radial integration by parts.

Use the same model and initial conditions, including the original or [oscillation preparation](../HDBLAST_AFTER_CONTACT_20261213/match.md) with the [stated shell bounds](../HDBLAST_INITIAL_STATE_20261213/logshell.md). The argument uses $0<Z_E<.04$, $1+\chi\ge.9997$ where $\chi=G(0)-Z_E$ is the static electric response in the earlier study. It allows the [matched coefficients](../HDBLAST_AFTER_CONTACT_20261213/calibration.md) when their stated contact and shell assumptions hold.

Write $t$ for conformal time throughout this note. Define
$$
 U(t)=\int_0^t |(g-c)x|\,ds,\qquad
 e(t)=\int_0^t\widetilde{\mathcal J}\,ds-\chi y(t).
$$
On every prefix with $t\le T=400000$, $\sup|y|\le10^{-9}$ and $U(t)\le2\times10^{-9}$, we prove
$$
 \boxed{|e(t)|<10^{-16}+.002 U(t),\qquad
 \int_0^t |y'|\,ds<1.3\times10^{-11}+1.8U(t).}
$$
In particular $(1+\chi)y(t)=\int_0^t(g-c)x\,ds-e(t)$. This is an estimate on the nonlinear, finite-cutoff solution before a specified exit. The [checker](memory.py) uses integer and rational arithmetic.

## 1. Uniform inputs

Put $k_0=.00466>\kappa=q^2/(2\pi^2)$, $p_*=3.61>\sqrt{13}$ and $m_*=.286<\mu$. The site matrix $\mathcal P$ has norm at most $p_*$ and orthonormal columns in normalized spatial $L^2$. Denote $h=(p+F,m)$, $v=h'=(\mathcal P y,m')$, $a=v'$, $\omega=|h|$, $w=\omega(0)$. The known shell bounds give $|g-c|\le1.88$ in operator norm and
$$
 |m'|\le V_1=1.9\times10^{-11},\qquad
 |m''|\le V_2=7.5\times10^{-17},\qquad
 \int |m''|\le V_a=1.8\times10^{-11}.
$$
For the last two bounds, in proper time the shell estimates imply $|\dot H|\le.14+j_{\rm in}^2+(j_{\rm in}-b_s u)^2$. Reapply the earlier scalar interval enclosures to each incident knot through proper time $T/\lambda$ for all four files. Bounding both terms on the same knot gives $|\dot H|<50$. The earlier integral bound on the sum of the two squares is .0264 in proper time. Now use $m''=\mu\alpha^3(\dot H+2H^2)/\lambda^2$ and $\lambda\,dt_{\rm proper}=\alpha\,dt$.

At contact $j_{\rm in}=u=0$ so $|\dot H|\le .14$. In the [graph formula](../HDBLAST_AFTER_CONTACT_20261213/history.md) the second numerator vector therefore has norm at most $C_0=2.5\times10^{-19}$, using $|y'_0|<3\times10^{-26}$. The full slope has norm at most $j/w^2$, $j=7.5\times10^{-15}$. For all prefixes the total path length of $h$ is at most
$$
 D=T(p_*10^{-9}+V_1)<\epsilon m_*,\qquad
 \epsilon=.006,\quad z=1-\epsilon,\quad b=1+\epsilon.
$$
Thus $\omega\ge zw$. For unshifted, absolutely integrated terms use
$$
 I_3=26 k_0,\qquad I_j=3 k_0/m_*^{j-4}\quad(j\ge4)
$$
as bounds on $\kappa\int_0^K r^2 w^{-j}dr$. Here $K\le 2.5\times10^{10}$.

## 2. The oscillatory terms in the exact current

Use the parallel frame $W$ and off-diagonal blocks $L,L_1$ of [the spinor identities, Section 5](../HDBLAST_AFTER_CONTACT_20261213/history.md). The frame rotates Clifford vectors. More explicitly, define $O_0=I$,
$$
 O'=\frac{vh^\top-hv^\top}{\omega^2}O,\qquad
 W^\dagger\Gamma(d)W=\Gamma(O^\top d).
$$
The second identity follows by differentiating it and using the Clifford anticommutator in $[P',P]$, where $P$ is the positive projector. With $\Pi_0=I-h_0 h_0^\top/w^2$ set $M_{ts}=O_t\Pi_0 O_s^\top$. Its norm is at most one. The portion of $L(t)$ from $-L_1'(s)$ contributes the following four-vector to the instantaneous current integrand, integrated over $0\le s\le t$,
$$
 \frac{M_{ts}}{\omega_s^2}\left[a_s-3\frac{h_s\cdot v_s}{\omega_s^2}v_s\right]
 \sin\left(2\int_s^t\omega_\ell\,d\ell\right).
$$
Indeed the two transported Clifford vectors have the trace pairing $2\Pi_0$ at contact. In the endpoint expression $Q_d(t)=\operatorname{Re}[i\operatorname{tr}(D_d L)/\omega_t]$ for the primitive, the corresponding factor is $-\cos(2\int_s^t\omega_\ell\,d\ell)/(2\omega_t)$ in place of the sine. Other terms are bounded in Section 5.

We need three momentum-integrated kernels. The first maps the acceleration $a_s$ to the current, the second maps $v_s\otimes v_s$ to the current, and the third maps $a_s$ to the endpoint term in the primitive. All estimates below use operator norms, including the bilinear norm in the second case.

## 3. Moving the radial center

For $\tau=t-s>0$ let $\Phi(p)=\tau^{-1}\int_s^t\omega_\ell(p)\,d\ell$. This strictly convex coercive function has a unique minimum at $p_c$. The stationarity equation makes $-p_c$ a weighted mean of the $F_\ell$ with positive weights proportional to $1/\omega_\ell(p_c)$. Write $p=p_c+r n$ for a unit vector $n$, $r\ge0$. For every $\ell$ between contact and $t$,
$$
 |(p_c+F_\ell,m_\ell-\mu)|\le D .
$$
To see this, for each point $F_i$ in that weighted mean, $|F_\ell-F_i|$ is bounded by total spatial variation, and $|m_\ell-\mu|$ by total mass variation. The length of the pair of these variations is bounded by $\int |v|$ by the triangle inequality in two dimensions. In particular $|p_c|\le D$ and the ball centered at zero cuts each new ray in a single interval from zero to a radius below $K+1$. The momentum cutoff is unchanged.

Use $w_r=\sqrt{r^2+\mu^2}$ as a radial comparison function in this section. Then $zw_r\le\omega_\ell\le b w_r$ and
$$
 C_\ell(r)=\frac{\partial_r^2\omega_\ell}{w_r''}
 =\frac{m_\ell^2+|(p_c+F_\ell)_\perp|^2}{\mu^2}
   \left(\frac{w_r}{\omega_\ell}\right)^3
 \in [c_-,c_+]=[z^2/b^3,b^2/z^3].
$$
Here $\perp$ refers to $n$. Radial total variation obeys
$$
 \operatorname{TV}\log(w_r/\omega_\ell)\le J=\frac{\pi\epsilon}{2z^2}.
$$
Indeed the radial log derivative is a component of $h/|h|^2$. The derivative of this map has norm $1/|h|^2$, so the log derivative difference is at most $D/(z w_r)^2$. Integrate along the ray. Thus $\operatorname{TV} C_\ell\le3c_+ J$.

Both $\Phi'$ and $w_r'$ vanish at zero. The ratio $\Phi'/w_r'$ is the running $w_r''$-weighted mean of the time average of $C_\ell$. Such averaging does not increase total variation. Split a function of bounded variation into a constant and the difference of two increasing functions and apply the mean to each. Consequently
$$
 B=\frac{r/w_r}{\Phi'}\le 1/c_-,\qquad
 \operatorname{TV}B\le3c_+J/c_-^2.
$$
For $H$ equal to $B$ times any two or three factors $w_r/\omega_\ell$, this gives $H\le1.05$, $\operatorname{TV}H<.062$.

The radial variation of a unit direction $h_\ell/\omega_\ell$ or its orthogonal projection is at most $t_p=b\pi/(2z^2)<1.6$, by integrating the perpendicular length divided by $\omega_\ell^2$. The radial derivative of the generator of $O$ has norm at most $3|v|/\omega^2$ by the product rule. Variation of constants between orthogonal matrices yields $\operatorname{TV}O_\ell\le3J$. Therefore $\operatorname{TV} M_{ts}\le t_m=6J+t_p<1.66$. These bounds are independent of the elapsed phase.

## 4. Kernel estimates

Multiply by the radial volume $r^2$ and divide by $\Phi'$ for one integration by parts against $\exp(2i\tau\Phi)$. For the first kernel the resulting matrix is $(r/w_r)HM_{ts}$. For the second it has scalar factor $-3r/w_r^2$ times $HM_{ts}$ and contraction with one unit direction $h_s/\omega_s$. The third has scalar factor $-r/(2w_r^2)$ times $HM_{ts}$. The residual scalar factors without $H$ vanish at zero and are monotone or have just one maximum. Their total variations including the upper endpoint cost at most twice their suprema, bounded respectively by $1$, $3/(2m_*)$, $1/(4m_*)$ before doubling.

For each kernel let $A$ bound the absolute radial integral and $C/\tau$ the bound by parts before the common factor $\kappa$. In the latter, use half the scalar supremum times $2\sup H+\operatorname{TV}H+(\sup H)t_m$, adding $(\sup H)t_p$ inside the bracket for the second kernel. The checker uses the unrounded bounds from Section 3. At short times the absolute estimates use $\int_0^{K+1}r^2/w_r^3\,dr<26$.

| Input and output | $A$ | $C$ | Bound on the integrated kernel norm |
|---|---:|---:|---:|
| Acceleration to current | $1.1K$ | 1.95 | $S=.35$ |
| Quadratic velocity to current | 82 | 15 | $S_q=1.3$ |
| Acceleration to primitive | 14 | 1.75 | $G=.135$ |

The last column integrates $k_0\min(A,C/\tau)$ up to $T$, using $K=2.5\times10^{10}$ in this majorant. The ray bounds hold for each direction and site. They remain valid after normalized angular averaging. Because the majorant depends only on elapsed time it bounds the operator on both time $L^1$ and $L^\infty$, with spatial $L^2$ and the orthonormal projection back to the two waves.

## 5. Closing the comparison

On a prefix ending at $t$ write $U=U(t)$ and take the two proposed bounds as bootstrap inequalities,
$$
 E=10^{-16}+.002U,\qquad L_* =1.3\times10^{-11}+1.8U .
$$
Then $|y|\le Y=(U+E)/.9997$ by the integrated wave equation, and we use
$$
 V=p_*Y+V_1,\quad v_*=Y+V_1
$$
for bounds on the site supremum and spatial $L^2$ norm of $v$. The acceleration has time $L^1$ bounds $p_*L_*+V_a$ and $L_*+V_a$ in those respective norms. Let
$$
 l_0=\frac{C_0}{8m_*}+\frac{j^3}{m_*^4},\qquad
 \ell=\frac{V+p_*L_*+V_a+3TV^2/(zm_*)}{4z^2}+l_0+10^{-15}.
$$
Use $\ell_2$ given by replacing the linear $V,p_*L_*$ and quadratic $V^2$ in the numerator by $v_*,L_*$ and $Vv_*$ respectively. Then $w^2\|L\|$ has bounds $\ell,\ell_2$ in the same two spatial norms at each momentum. Indeed these are the bounds from $L_1$, its integrated derivative, the initial correction and the higher commutator in the earlier spinor identities. The diagonal blocks have norm at most $2\ell^2/w^4$ by the projector equation while the deviation stays below $1/2$. The commutator error satisfies $\|\mathcal R\|\le4V\ell^2/w^5$, and $4TV\ell^2/m_*^3<10^{-15}$. This closes both estimates by continuity, with the pointwise square replaced by the square of the local block bound whenever spatial averaging is used.

Let $d=\sup|y'|$. After separating the acceleration kernel, the current is bounded by the following remainder in the time supremum,
$$
 R=C_0 I_3/2+4j^3 I_6+8I_4\ell\ell_2
       +16T I_5 V\ell\ell_2+S_q Vv_* .
$$
These terms account for the second graph correction, initial projector normalization, diagonal blocks, integrated commutator and quadratic kernel. The $L_1$ term in the instantaneous current vanishes. For the quadratic kernel, the spatial $L^2$ norm of the tensor square is at most $Vv_*$. For the acceleration kernel use $\|a\|_{L^2_{\rm space}}\le |y'|+|m''|$. Therefore
$$
 \int_0^t|y'|\,ds\le\frac{U+S V_a+T R}{.96-S}<L_*,
 \qquad
 d\le d_*=\frac{1.88(3.17\times10^{-18}+5.65\times10^{-9}TY)+S V_2+R}{.96-S}.
$$

For the primitive, retain the terminal contribution of $L_1$ in $Q_d$ at the contact momentum and mass. This yields $G_{\rm static}y$ by angular averaging, with $G_{\rm static}=Z_E+\chi$. The initial spatial term is zero. In changing $\Pi_h/(2\omega^3)$ to $\Pi_{h_0}/(2w^3)$ the error is bounded by $2|h-h_0|/(z w)^4$ by differentiation. The derivative of $D_d/\omega$ for a unit test vector is bounded by $2|v|/\omega^2$ using the orthogonal frame. In quadratic terms we can take the spatial $L^1$ norm and multiply by $p_*$ for projection. In particular $\||h-h_0|\,|v|\|_{L^1_{\rm space}}\le T v_*^2$. The primitive identity in the earlier calculation now gives
$$
\begin{aligned}
 |e(t)|\le{}&G(d_*+V_2)+C_0 I_4/(2z)+5j^3 I_7\\
 &+3 I_4 T p_* v_*^2/(2z^4)
 +T p_* I_4(8\ell_2^2+4 v_*\ell_2/z^2)\\
 &+32T I_6 V\ell\ell_2+2 I_4 p_* T v_*^2/z^4<E.
\end{aligned}
$$
The first line covers the acceleration kernel, the initial graph correction and its normalization. The second graph correction has real test trace at contact, so its imaginary part in $Q_d(0)$ vanishes. The next line covers the quadratic term, the diagonal blocks and the test derivative. The last line covers both commutator terms and the terminal coefficient change. The underlying trace estimates use rank two for each off-diagonal block. No estimate on the time derivative of the acceleration is used.

All comparison right sides are polynomials in $U$ with nonnegative coefficients. To prove the strict inequalities against affine allowances it suffices by convexity to check $0$ and $2\times10^{-9}$. The primitive upper bounds there are below $8.9\times10^{-17}$ and $2.76\times10^{-12}$ respectively. This rules out a first failure of either bootstrap bound while the stated field, forcing and time conditions hold.

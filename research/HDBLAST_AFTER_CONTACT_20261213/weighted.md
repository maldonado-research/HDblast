# Arbitrary prescribed drives and the electric cutoff limit

**The electric response converges on each fixed time interval as the momentum radius tends to infinity in this linear model. The limit still carries the growing mode.** The estimate at extremely large radii uses an exponential time weight. Its unweighted error factor can be enormous. A separate comparison for the radii of the previous shell study needs no such factor.

## 1. Statements

Use one harmonic and the definitions of [electric.md](electric.md), including its initial state. Let $v=f-cx_0$, so $v$ is a prescribed drive shifted by a constant seed term. Assume $v$ is absolutely continuous with square-integrable derivative on $[0,T]$, $0<T\le T_*=906000$, and use the same drive at all radii. Let $J$ denote integration from zero, and define
$$
 F=|v(0)|+\|v'\|_2,\qquad
 \|u\|_{\sigma,p}=\|e^{-\sigma\eta}u(\eta)\|_{L^p(0,T)},\qquad
 \widetilde{\mathcal J}_K=v-d_K-c^2J^2d_K .
$$
The last relation is the equation of motion for the subtracted current. For $Q_K$ equal to **either** $d_K=y_K'$ or $\widetilde{\mathcal J}_K$, we obtain
$$
\begin{array}{ll}
 \|Q_K-Q_L\|_\infty\le .015 F/\sqrt K,
   &10^6\le K\le L\le2.5\times10^{10},\\[3pt]
 \|Q_K-Q_\infty\|_{\Sigma,\infty}\le1700 F/\sqrt K,
   &K\ge\Sigma=\exp(1/a+3).
\end{array}
$$
Here $\Sigma=e^3 K_*$ is already beyond the change of sign of $1-Z_K$. No comparison across that transition follows. In the **finite shell range** $10^6\le K\le2.5\times10^{10}$ there is also an estimate independent of derivatives in $L^2$,
$$
 \max\big(\|d_K-v\|_\infty,\|\widetilde{\mathcal J}_K\|_\infty\big)
 \le .032|v(0)|+.052\int_0^T |v'(\eta)|\,d\eta .
$$
In particular the free response for a nonzero seed keeps its initial sign in this range and interval. These are response estimates about the frozen vacuum. A drive depending on the evolving waves or on $K$ requires additional control.

## 2. Two estimates for a causal inverse

Write $p_K(\eta)=\int_0^K W(r)\Omega_r\sin(\Omega_r\eta)\,dr$ and define
$$
 \mathcal D_K=(1-Z_K)\operatorname{Id}+p_K*+c^2J^2,\qquad
 U_K=\mathcal D_K^{-1},\qquad h_R=p_R+c^2\eta .
$$
The star denotes causal convolution. At each finite radius considered, $1-Z_K\ne0$ gives invertibility on a finite interval by the Volterra series. Differentiating the electric memory and using the prepared acceleration gives
$$
 d_{0K}=v(0)/C_K,\qquad d_K=d_{0K}+J U_K G_K,\qquad
 G_K=v'-d_{0K}h_R .
$$
In particular the initial forcing in the derivative equation uses the fixed band only.

For $s=\sigma+i\tau$, $\sigma>0$, integrate by parts in $B_K$ using $\rho$ from [the electric derivation](electric.md). This function rises from zero to at most $a$. Thus
$$
 \operatorname{Re}B_K(s^2)
 =\frac12\int_{2\mu}^{\Omega_K}\rho'(\nu)
 \log\left|\frac{s^2+\Omega_K^2}{s^2+\nu^2}\right|d\nu,\qquad
 |\operatorname{Re}B_K(s^2)|
 \le\frac a2\log(1+\Omega_K^2/\sigma^2).
$$
For the latter inequality apply the triangle inequality to the ratio and its reciprocal, using $|s^2+w^2|\ge\sigma^2$.

* In the finite range choose $\sigma=1/T_*$. The logarithm is below 80. Hence $\operatorname{Re} D_K(s^2)\ge .96-40a-c^2 T_*^2>1/1.125$.
* For $K\ge\Sigma$ choose $\sigma=\Sigma$. Since $\Omega_K<2.1K$, the logarithm is below $2\log(K/\Sigma)+2$. Thus $\operatorname{Re}D_K(s^2)\le1-a\log\Sigma+a+c^2/\Sigma^2<-a$.

Apply the [weighted Plancherel argument](trace.md) to $\mathcal D_K$ in the first case and $-\mathcal D_K$ in the second. In detail, extend any test function by zero off $[0,T]$. Its exponentially weighted inner product with the causal operator on the interval can be computed on the full line since the test function vanishes outside. Its real part is bounded by the signed multiplier inequalities above. Consequently on $L^2(0,T)$ in the weighted norm,
$$
 \|U_K\|_{\sigma,2\to2}\le M,\qquad
 M=1.125\quad\text{or}\quad M=1/a
$$
respectively. The large shift is essential to this second argument.

## 3. A bound on the difference of histories

For $K\le L$ in the same range, $J(\mathcal D_L-\mathcal D_K)$ has convolution kernel
$$
 h_{KL}(\eta)=C_L-C_K-\int_{\Omega_K}^{\Omega_L}
                         \rho(\nu)\cos(\nu\eta)\frac{d\nu}{\nu}.
$$
Since $W(r)=a(r/\omega)^3(1+\mu^2/(2\omega^2))/r$, we have $0\le a/r-W(r)\le3a\mu^2/(2r^3)$. Hence
$$
 |C_L-C_K|\le .062a/K^2,\qquad
 |d_{0K}-d_{0L}|\le .07a|v(0)|/K^2.
$$
Cosine and sine Plancherel on the half-line, followed by restriction to $[0,T]$, give
$$
 \|h_{KL}\|_{\sigma,2}\le .062a\sqrt T/K^2+a\sqrt{\pi/(4K)}
 \le .9a/\sqrt K,\qquad
 \|p_R\|_2\le a\sqrt{\pi\Omega_R/2}<2.8 .
$$
In particular $\|h_R\|_2<2.81$ and $\|G_K\|_{\sigma,2}\le2.88 F$.

Scalar Volterra convolutions and their inverses commute. Use
$$
 J(U_K-U_L)G_K=h_{KL}*U_KU_L G_K.
$$
Exponential weights distribute across convolution. By Cauchy–Schwarz the weighted supremum of a convolution is bounded by the product of the weighted $L^2$ norms. Thus
$$
 \|d_K-d_L\|_{\sigma,\infty}
 \le \left[\frac{.07a}{K^2}(1+2.81\sqrt T M)
       +\frac{.9a}{\sqrt K}M^2\,2.88\right]F.
$$
The current comparison costs a factor at most $1+c^2T^2/2$. Removing the weight in the finite range costs a further factor at most $e$. These yield the first two estimates in section 1 by [rational arithmetic](weighted.py), taking a Cauchy limit in the second range. A finite time interval has equivalent weighted and unweighted uniform norms. Uniform convergence on that interval does not imply a bounded limiting response at late times.

For a constant drive the limit is the same as the free step limit of [electric.md](electric.md), with $v(0)=-cx_0$ for a free seed. Indeed the finite trajectories are identical for every $K$, and a uniform limit on each compact interval is unique. The estimates above also work for any fixed longer interval with larger constants depending on its length in the high-radius range. For a constant drive the high-radius estimates before the numerical substitutions grow at most polynomially in $T$ after weighting. One may therefore pass to the Laplace transform on $\operatorname{Re}s>\Sigma$ by dominated convergence. This gives precisely the limiting symbol $d_{0\infty}(1-H_R(s^2)/D_\infty(s^2))/s$.

## 4. A direct comparison at the finite shell radii

Here set $A=1-Z_K>.96$ and temporarily move $c^2J^2d_K$ to the right as part of a drive $w=v-c^2J^2d_K$. The coefficients $a,c$ and the contact state are unchanged. Put
$$
 D^0(z)=A+B_K(z),\qquad
 S_1(z)=1/D^0(z),\qquad
 S_0(z)=\frac{A+B_K(z)-B_R(z)}{C_KD^0(z)} .
$$
The step kernels $s_j(\eta)$ are the inverse Laplace transforms of $S_j(s^2)/s$. The response to $w$ is $d_K=w(0)s_0+s_1*w'$. Both $S_j(0)=1/D^0(0)$, while $S_1(\infty)=1/A$ and $S_0(\infty)=1/C_K$.

For these two kernels,
$$
 2S_j(0)-S_j(\infty)\le s_j(\eta)\le S_j(\infty).
$$
To see this, first replace the radial integrals by positive quadrature with distinct frequencies on each side of $R$. Each simple zero of $D^0$ lies on the negative real axis. Indeed $D^0$ decreases strictly between consecutive poles, runs from $+\infty$ to $-\infty$ on each gap and has one additional zero left of all poles, accounting for the full numerator degree. At each zero $z_*$ the numerator of $S_0$ is positive. If $-z_*\le\Omega_R^2$, all high-band denominators are positive. If $-z_*>\Omega_R^2$, the numerator equals $-B_R(z_*)>0$. Thus all residues of $S_j$ are negative because $(D^0)'(z_*)<0$. Poles of $D^0$ are removable in $S_j$. The step kernels are therefore $S_j(0)+\sum_\ell b_\ell\cos(\omega_\ell\eta)$ with $b_\ell\ge0$ and $\sum b_\ell=S_j(\infty)-S_j(0)$. Use quadrature with the exact contact normalization of each discrete measure. The underlying Volterra kernels and contact constants converge uniformly on fixed time intervals, so the responses converge by the Volterra series, giving the same bounds for the continuous band.

Direct integration with $x=K/\omega_K$ gives
$$
 D^0(0)=1+a[\operatorname{asinh}(K/\mu)-x+x^3/6-\log K]
 \ \in (1,1+3a).
$$
Using $.978<C_K<1$ we obtain $|s_0-1|<.0318$, $|s_1-1|<.051$ and $|s_1|\le1/A$. Write $V=|v(0)|+\int_0^T|v'|$, $\delta=c^2T^2/2$. The restoring contribution is bounded by $\delta\|d_K\|_\infty/A$ in the step representation. Hence
$$
 \|d_K\|_\infty\le1.051V/(1-\delta/A)<1.052V,\quad
 \|d_K-v\|_\infty\le .0318|v(0)|+.051\int_0^T|v'|
                    +\delta\|d_K\|_\infty/A
$$
for $V>0$, with zero response when $V=0$. The current adds at most $\delta\|d_K\|_\infty$ to the last bound. This proves the stated finite-range comparison. It makes no inference about the nonlinear response to a finite background pulse.

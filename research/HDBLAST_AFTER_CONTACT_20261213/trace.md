# Post-contact convergence in the frozen gravitational channel

**The mass response has a stable cutoff limit in a linear model with feedback.** The mass changes because the shell moves. The same mass change perturbs a Dirac vacuum whose stress acts back on the shell. The sign of this feedback differs from that in the electric wave equation. We find no growing pole in this mass channel. The calculation below also bounds the change of the acceleration history as the cutoff rises.

## 1. Reduction and result

Use the [subtracted shell equations](https://github.com/maldonado-research/HDblast/blob/13b8ab61d6a724b83ce55469f7a7e40894b6e646/research/HDBLAST_INITIAL_STATE_20261213/logshell.md) with primes denoting conformal time $\eta$ and dots proper time. Write $m=\mu\alpha$, $\alpha=a/a_0$, $H=\dot a/a$. The identity
$$
 m''=\frac{\mu\alpha^3}{\lambda^2}(\dot H+2H^2)
$$
gives a curvature term $-m/(a_0\lambda)^2$ and a trace term with positive coefficient $+(1+\widetilde E)\epsilon\mu^2/\lambda^2$ times the subtracted fourth Dirac response $\widetilde I_4$. Indeed $\dot H$ contains $+(1+\widetilde E)\epsilon\widetilde M/\alpha^3$ and $\widetilde M=\mu\widetilde I_4$.

Take the Dirac first variation at zero impulse and constant mass $\mu$. Denote the mass perturbation by $u$, with $u(0)=0$, $u'(0)=v_0$, $u''=b$. Freeze $1+\widetilde E$ at one. Group all prescribed drives into $g$ independent of cutoff. Let $J$ denote integration from zero and set
$$
 b_K+k^2 J^2 b_K=g+\gamma\widetilde I_{4,K},\qquad
 \gamma=\frac{\epsilon\mu^2}{\lambda^2},\qquad
 k=0\quad\text{or}\quad k=1/(a_0\lambda).
$$
The second choice retains the curvature dependence on $J^2 b_K$. The constant and linear parts of the curvature force are then included in $g$. The first treats the entire geometric drive as prescribed. We freeze the other shell variables or absorb their effects as external inputs. This calculation leaves out the nonlinear quantum dynamics on the actual contracting solution. In the linear vacuum calculation angular integration removes the electric and mass cross terms because they are odd in momentum.

For $K\ge R=10^6$, $0<T\le906000$ and $g$ absolutely continuous on $[0,T]$ with $g'\in L^2$, set $G=|g(0)|+\|g'\|_2$. Use the initial graph specified below. Let $b_{\rm cl}$ solve the same driven equation with $\gamma=0$. There are uniform limits on $[0,T]$ satisfying
$$
 \boxed{\begin{aligned}
 \|b_K-b_\infty\|_\infty &\le 2\times10^{-46}G/\sqrt K,\\
 \|\widetilde I_{4,K}-\widetilde I_{4,\infty}\|_\infty &\le .003\,G/\sqrt K,\\
 \|b_K-b_{\rm cl}\|_\infty &\le 4\times10^{-40}G .
 \end{aligned}}
$$
These are absolute bounds in the model units with reference momentum one. In particular the smallness of the gravitational correction reflects $\gamma<8.1\times10^{-44}$. It does not bound all effects of charged matter on the scalar field.

## 2. Linear response and the initial data

Write $r=|p|$, $\omega=\sqrt{r^2+\mu^2}$, $\Omega=2\omega$, $\kappa=q^2/(2\pi^2)$, $c_m=\kappa/2$ and
$$
 \rho_m(r)=c_m r^4/\omega^5,\qquad
 p_K(\eta)=\int_0^K\rho_m(r)\Omega\sin(\Omega\eta)\,dr .
$$
The star denotes causal convolution. Use the [two-term graph](https://github.com/maldonado-research/HDblast/blob/13b8ab61d6a724b83ce55469f7a7e40894b6e646/research/HDBLAST_INITIAL_STATE_20261213/contact.md) to first order. The mass-only Hamiltonian reduces to two copies of $r\sigma_z+m\sigma_x$. In the moving energy basis the first-order positive amplitude relative to the negative phase solves
$$
 A'+i\Omega A=\frac{r}{2\omega^2}u',\qquad
 A(0)=\frac{rv_0}{4i\omega^3}+
 \mathbf 1_{r\ge R}\frac{r b_K(0)}{8\omega^4}.
$$
This follows by differentiating the diagonalizing angle $\tfrac12\arctan(m/r)$, with the equations at $r=0$ obtained by continuity. The first-order vector trace in the mass direction is $4(r/\omega)\operatorname{Re}A$ including both spins. The real part of the integral uses $\cos(\Omega(\eta-\tau))u'(\tau)$. Integrating by parts cancels the initial slope term against the imaginary graph amplitude. Thus
$$
 \widetilde I_{4,K}
 =p_K*b_K+b_K(0)\int_R^K\rho_m(r)\cos(\Omega\eta)\,dr
  -c_m b_K\log K .
$$
The first preparation cancels the slope transient. The second supplies the high-frequency cosine needed to match the acceleration at contact. The system determines
$$
 C_K b_K(0)=g(0),\qquad
 C_K=1+\gamma c_m\log K-\gamma\int_R^K\rho_m(r)\,dr .
$$
Since $0\le1-(r/\omega)^5\le5\mu^2/(2r^2)$,
$$
 1\le C_K<1+3\times10^{-45},\qquad
 0\le C_L-C_K\le .11\gamma c_m/K^2\quad (L\ge K).
$$
Differentiating the response using the contact equation gives the central cancellation
$$
 \mathcal D_K b_K'=g'+\gamma b_K(0)p_R-k^2 Jb_K,\qquad
 \mathcal D_K=(1+\gamma c_m\log K)\operatorname{Id}-\gamma p_K*.
$$
Only the **fixed** band $[0,R]$ drives the initial transient on the right. For finite $K$ the equation with the stated initial value is a linear Volterra equation of the second kind for $b'_K$ with bounded kernel on each finite interval. Its iterates converge by the factorial bound on time-ordered integrals.

## 3. Why the inverse is bounded

The Laplace symbol is $D_K(s)=1+\gamma c_m\log K-\gamma P_K(s)$ with
$$
 P_K(s)=\int_0^K \rho_m(r)\frac{\Omega^2}{s^2+\Omega^2}\,dr
 =c_m\int_{\Omega_0}^{\Omega_K} f(w)\frac{w\,dw}{s^2+w^2},
 \qquad f(w)=(1-\Omega_0^2/w^2)^{3/2},\quad
 \Omega_j=2\sqrt{j^2+\mu^2}.
$$
For $\operatorname{Re}s>0$, write $y=|\operatorname{Im}s|$. Integration by parts gives
$$
 \operatorname{Re}P_K(s)
 =\frac{c_m}{2}\int_{\Omega_0}^{\Omega_K} f'(w)
 \log\left|\frac{s^2+\Omega_K^2}{s^2+w^2}\right|\,dw .
$$
The modulus in the logarithm is at most $1+\Omega_K^2/(\Omega_0|w-y|)$, since $|s^2+w^2|=|s+iw||s-iw|$. The log is therefore at most $2\log K+3+\log_+(1/|w-y|)$, where $\log_+x=\max(0,\log x)$. Here $1+\Omega_K^2/(\Omega_0 K^2)<9$. The nonnegative derivative $f'$ integrates to at most one, is bounded by $3/\Omega_0<6$ and the last logarithm integrates to at most two. Thus throughout the open right half-plane
$$
 \operatorname{Re}D_K(s)\ge 1-8\gamma c_m>0,\qquad
 M=(1-8\gamma c_m)^{-1}<1+2\times10^{-45}.
$$
The local uniform limit of $D_K$ there exists by subtracting $c_m/r$ from the integrand at large $r$, leaving a tail of order $r^{-3}$ on compact sets. The same bound holds for that limit.

For clarity, even the curvature term gives no open right-half-plane zero. A zero of $D_K(s)+k^2/s^2$ requires $z=s^2$ with $|z|\le M k^2<2k^2$ when $k>0$. Write $\mathscr D(z)=D_K(s)$. In that disk,
$$
 \operatorname{Im}(z\mathscr D(z))=\operatorname{Im}z\left[
 1+\gamma c_m\log K-\gamma\int_0^K
 \rho_m(r)\frac{\Omega^4}{|\Omega^2+z|^2}\,dr\right].
$$
The bracket exceeds $.99$. At $z=0$ the bracket is $\mathscr D(0)=1-\gamma c_m\ell_K$ with
$$
 \ell_K=\operatorname{asinh}(K/\mu)-x-x^3/3-\log K,\qquad
 x=K/\sqrt{K^2+\mu^2},\qquad 0<\ell_K<4.
$$
This follows by integrating $r^4/\omega^5$ and using $\log(2/\mu)>4/3$ and $\operatorname{asinh}(K/\mu)<\log(3K/\mu)$. The decrease in the bracket is at most $4\gamma c_m k^2/\Omega_0^2$ by $(1-t)^{-2}\le 1+4t$ for $0\le t\le1/4$ and $\int_{\Omega_0}^\infty w^{-3}dw=1/(2\Omega_0^2)$. These comparisons pass to the limit. Thus $z\mathscr D(z)=-k^2$ would require real $z$ and consequently positive $z$ when $\operatorname{Re}s>0$, which is impossible. This argument permits neutral oscillations on the imaginary axis.

## 4. Bounds for the evolving histories

Write $U_K=\mathcal D_K^{-1}$ on $L^2(0,T)$. It has norm at most $M$. To see this, extend a test function by zero outside $[0,T]$ and apply Fourier Plancherel after weighting by $e^{-\sigma\eta}$, $\sigma>0$. The real part of the inner product with its image under $\mathcal D_K$ is bounded below by $(1-8\gamma c_m)$ times the squared weighted norm by section 3. The test function is zero beyond the interval so only the image through $T$ enters. Let $\sigma\downarrow0$ and use Cauchy–Schwarz. Finite-radius Volterra inversion supplies existence. The operators, their inverses and $J$ commute as scalar causal convolution operators on the interval.

The sine transform bound gives $\|p_R\|_2\le c_m\sqrt{\pi\Omega_R/2}$ since $p_R=c_m\int_{\Omega_0}^{\Omega_R} f(w)\sin(w\eta)\,dw$. Consequently $\gamma\|p_R\|_2<3.5\times10^{-43}$. Set
$$
 G_K=g'+\gamma b_K(0)p_R-k^2 Jb_K,\qquad
 \delta=M k^2 T^2/\sqrt3<1.1\times10^{-7}.
$$
From $b_K=b_K(0)+JU_K G_K$, $\|Jb_K\|_2\le T^{3/2}\|b_K\|_\infty/\sqrt3$ and $\|Ju\|_\infty\le\sqrt T\|u\|_2$ we obtain
$$
 (1-\delta)\|b_K\|_\infty\le
 (1+\sqrt T M\gamma\|p_R\|_2)|g(0)|+\sqrt T M\|g'\|_2 .
$$
Thus $\|b_K\|_\infty\le953G$ and $\|G_K\|_2\le1.001G$.

For $L\ge K$ the operator $J(\mathcal D_L-\mathcal D_K)$ has convolution kernel
$$
 h_{KL}(\eta)=\gamma c_m\left[
 \int_K^L(1-(r/\omega)^5)\frac{dr}{r}
 +\int_{\Omega_K}^{\Omega_L}\frac{f(w)}w\cos(w\eta)\,dw\right].
$$
Cosine Plancherel yields
$$
 \|h_{KL}\|_2\le\gamma c_m\left[
 .11\sqrt T/K^2+\sqrt{\pi/(4K)}\right]
 \le .9\gamma c_m/\sqrt K .
$$
Use $J(U_K-U_L)G_K=h_{KL}*U_K U_L G_K$ and the pointwise Cauchy–Schwarz bound for convolution. Writing $\Delta b=b_K-b_L$ gives
$$
 (1-\delta)\|\Delta b\|_\infty
 \le (1+\sqrt T M\gamma\|p_R\|_2)|\Delta b(0)|
     +\|h_{KL}\|_2 M^2\|G_K\|_2 .
$$
The contact estimate in section 2 gives $|\Delta b(0)|\le .11\gamma c_m |g(0)|/K^2$. This proves the claimed Cauchy bound. The original feedback equation then bounds the response error by $(1+k^2T^2/2)\|\Delta b\|_\infty/\gamma$. Both histories therefore converge uniformly through contact.

For the classical comparison $J(\mathcal D_K-\operatorname{Id})$ has kernel
$$
 \gamma c_m\left[-\ell_K+\int_{\Omega_0}^{\Omega_K}
 \frac{f(w)}w\cos(w\eta)\,dw\right]
$$
of $L^2(0,T)$ norm at most $3811\gamma c_m$. Subtract the classical equation using $J(U_K-\operatorname{Id})G_K$ and the same bounds. This gives
$$
 (1-\delta)\|b_K-b_{\rm cl}\|_\infty
 \le (3\times10^{-45}+\sqrt T\gamma\|p_R\|_2)|g(0)|
    +3811\gamma c_m M\|G_K\|_2 .
$$

## 5. A curvature-only illustration

Take $k=1/(a_0\lambda)$, $v_0=\mu H_0/\lambda$ and $g=-k^2(\mu+v_0\eta)$. Then
$$
 b_{\rm cl}=-k^2\left(\mu\cos(k\eta)+\frac{v_0}k\sin(k\eta)\right).
$$
Since $kT<.00043$, $|v_0|<3\times10^{-14}$ and $G<2k^2\mu$, the relative difference $|b_K-b_{\rm cl}|/(k^2\mu)$ is below $8\times10^{-40}$ and $|b_K/(-k^2\mu)-1|<2\times10^{-7}$. This illustration drops the incident and reflected fluxes, gap residual and other matter contributions to the geometric drive. It is a test of one linear feedback mechanism on the shell scales.

[The arithmetic checker](trace.py) verifies conservative numerical margins with rational inequalities using the [archived shell bounds](https://github.com/maldonado-research/HDblast/blob/13b8ab61d6a724b83ce55469f7a7e40894b6e646/research/HDBLAST_INITIAL_STATE_20261213/logshell.md) for $q=.303$, $.28611<\mu<.28612$, $a_0>4.699$, $452540941<\lambda<452540942$ and $1.999\times10^{-25}<\epsilon<2.001\times10^{-25}$. Neither the linearization nor a small gravitational correction justifies a nonlinear or spatial cutoff limit for the coupled system.

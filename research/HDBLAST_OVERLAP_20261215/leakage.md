# How fast can a partially resolved decay change a dark population?

[Reproducible checks](leakage.py) · [Rotating decay direction](../HDBLAST_MIXING_BOUND_20261215/rotation.md)

**Even a bath with no inverse reactions can increase a projected population while the total population falls.** The amount depends on the initial coherence. This note finds the sharp instantaneous range allowed by Pauli exclusion, then bounds both ends using only the duration of a centered resolution window and the spread of the particle energies.

## Model and units

At one momentum $p$ in one block of size $b$, take energies and rates in units of the field mass $m$, and window time $t$ in units of $1/m$. Set

$$
 h_j=\sqrt{p^2+\mu^2r_j^2},\quad
 \gamma_j=\eta\mu^2r_j^2/h_j,\quad
 G=\sum_j\gamma_j,\quad v_j=\sqrt{\gamma_j/G},\quad Q=I-vv^\dagger .
$$

Here $\mu>0$, $r_j>0$ and $\eta>0$. At zero coupling the collision term vanishes. Call $v$ the bright direction and its complement the dark sector of the fully coherent model. Keep this reference projector in the partially resolved model. For a probability law of $t$ let

$$
 \Gamma_{ij}=\sqrt{\gamma_i\gamma_j}\,\mathbb E\,e^{i(h_i-h_j)t},\qquad
 C(F)=f\Gamma-\tfrac12(\Gamma F+F\Gamma),\qquad 0\le f\le1 .
$$

This is a proposed rate law. Its window encodes distinguishability of final states. No particular plasma or detector fixes that law here. Writing $\phi_j(t)=v_j e^{ih_jt}$ gives $\Gamma=G\,\mathbb E\,\phi\phi^\dagger\succeq0$ with trace $G$. The gain for $I-F$ is $(1-f)\Gamma$, so the collision equation preserves $0\preceq F\preceq I$ by variation of constants.

We bound $Z=\mathrm{tr}[Q C(F)]$. For expansion time $n=\log a$ with $H=gmq$, the contribution to the projected derivative is $Z/(gq)$. Motion of $Q$, Hamiltonian mixing and production jumps require separate terms. These instantaneous bounds by themselves give no integrated heating time.

## Exact attainable interval

Put $D=Q\Gamma Q$, $u=Q\Gamma v$ and $d=\mathrm{tr}\,D$. In the bright and dark decomposition,

$$
 B=\tfrac12(Q\Gamma+\Gamma Q)
 =\begin{pmatrix}0&u^\dagger/2\\u/2&D\end{pmatrix},
 \qquad Z=fd-\mathrm{tr}(BF).
$$

The restriction of $B$ to the dark subspace is positive semidefinite. Thus $B$ has at most one negative eigenvalue. If $u=0$ put $\ell=0$. Otherwise its negative eigenvalue is $-\ell$, with $\ell$ the unique positive root of

$$
 4\ell=u^\dagger(D+\ell I)^{-1}u,\qquad 0<\ell\le\|u\|/2 .
$$

The equation follows by eliminating the dark component. Its right side decreases to zero and is bounded above by $\|u\|^2/\ell$. The positive eigenvalues sum to $d+\ell$. Taking $F$ to be the positive or negative spectral projector of $B$ attains the lower or upper end of

$$
 \boxed{-(1-f)d-\ell\ \le Z\le\ fd+\ell .}
$$

Every intermediate value follows by convexity. The bounds hold for any bath fraction at each instant. For more general gain $0\preceq A\preceq\Gamma$, replace $fd$ by $\mathrm{tr}(QA)\in[0,d]$. For either model the sharp worst magnitude over the allowed gains and occupations is $d+\ell$. Extremizing anew at every time can overestimate what a single evolving state achieves.

**One dark mode.** For a rank-one projector $Q_w=ww^\dagger$ with $w^\dagger v=0$ and $\|w\|=1$, put $d_w=w^\dagger\Gamma w$. The anticommutator divided by two has eigenvalues $(d_w\pm\|\Gamma w\|)/2$ on the relevant two-dimensional span, with possible zeros. This follows by resolving $\Gamma w$ along $w$ and perpendicular to it. Use the same interval with $d_w$ and $\ell_w=(\|\Gamma w\|-d_w)/2$.

**Two levels.** At rest let $r=(0.4,1.6)$, so $v_j^2=(0.2,0.8)$. A centered uniform window of half-width $\pi/|h_1-h_2|$ gives zero off-diagonal overlap. Then $d/G=0.32$, $\|u\|/G=0.24$ and $\ell/G=0.04$. With $f=0$ the sharp interval in units of $G$ is $[-0.36,0.04]$. At its upper endpoint $\mathrm{tr}\,C(F)=-\mathrm{tr}(\Gamma F)<0$. The increase in one projection is compatible with overall loss.

## Bounds at finite spread

Assume $\mathbb E t=0$ and $T^2=\mathbb E t^2<\infty$. The law need not be symmetric. Let $X$ have values $h_j$ with probabilities $v_j^2$, and let $\sigma^2$ and $m_4$ be its variance and fourth central moment. Set $R=\max h_j-\min h_j$.

For an independent copy $Y$ of $X$ the exact identity $d/G=\mathbb E[1-\cos((X-Y)t)]$ gives $d\le G T^2\sigma^2$. To control coherence use $|\mathbb E_t e^{i\omega t}-1|\le\omega^2T^2/2$, from the integral Taylor remainder and centering. Apply it in each row of $(\Gamma-Gvv^\dagger)v$ and square the norm. Its bright and dark parts are $-dv$ and $u$. Hence

$$
 \begin{aligned}
 d^2+\|u\|^2
 &\le\frac{G^2T^4}{4}\mathbb E_X\!\left[(\mathbb E_Y(X-Y)^2)^2\right]\\
 &=\frac{G^2T^4}{4}(m_4+3\sigma^4)
 =\frac{G^2T^4}{8}\mathbb E(X-Y)^4
 \le\frac{G^2T^4}{4}R^2\sigma^2 .
 \end{aligned}
$$

Cauchy–Schwarz gives $d+\ell\le d+\|u\|/2\le(\sqrt5/2)\sqrt{d^2+\|u\|^2}$. Also $\|u\|^2\le(G-d)d$ by positivity, so $d^2+\|u\|^2\le Gd$. In particular the following bounds hold,

$$
 |Z|\le d+\ell\le G\min\!\left(1,\frac{\sqrt5}{4}T^2R\sigma\right)
 \le G\min\!\left(1,\frac{\sqrt5}{8}T^2R^2\right).
$$

For the cap $G$, one can directly use $|\mathrm{tr}(Q\Gamma F)|\le G\|FQ\|\le G$ for the loss at $f=0$, and replace $F$ by $I-F$ for $f=1$. For a single dark mode, $\|\Gamma w\|^2\le\|u\|^2+d^2$, so its worst magnitude is bounded by $G\min(1,T^2R\sigma/2)$.

For the [mass grid](../HDBLAST_MIXING_BOUND_20261215/README.md) take $r_j=1+\Delta[j/(b-1)-1/2]$, $0\le\Delta<2$. Every block obeys $G\le b\eta\mu$ and $R\le R_*=\Delta\min(\mu,\mu^2/p)$ using the mass and squared-mass derivatives, respectively. At $p=0$ use $R_*=\mu\Delta$. For $b=53,54$ and $\Delta\le10^{-4}$ the rotating-direction variance bound gives $\sigma\le0.59R_*/2$. Indeed the new weights relative to $r_j/b$ increase by at most $(2+\Delta)/(2-\Delta)$, and $(54/156)(2+\Delta)/(2-\Delta)<0.59^2$. Therefore

$$
 |Z|\le G\min(1,0.165\,T^2 R_*^2).
$$

Sum the bounds over blocks before dividing by $gq$ for an expansion estimate. For bounded $T$ the extra rate is at most quadratic in the spread. If the window grows like $1/\Delta$ or faster this suppression need not hold. A displaced window can introduce a first-order phase relative to the chosen reference vector.

## Leading small-spread coefficient

For fixed $b,p,\mu$ and a fixed centered law with finite variance, write $x_j=j/(b-1)-1/2$, $s_k=b^{-1}\sum_j x_j^k$, $c=\mu^2/\sqrt{p^2+\mu^2}$ and $e_j=1/\sqrt b$. Define $X_0=\operatorname{diag}(x_j)$. The rate matrix has the expansion

$$
 \frac{\Gamma_{ij}}G-v_i v_j
 =-\frac{T^2 c^2\Delta^2}{2b}(x_i-x_j)^2+o(\Delta^2).
$$

This uses twice differentiability of the characteristic function at zero. Apply $Q$ to the residual after subtracting the **current** bright projector. To leading order $Q$ may now be replaced by $I-ee^\dagger$. After factoring out $G T^2 c^2\Delta^2$, the limits of $D$ and $u$ for $T>0$ are

$$
 (X_0 e)(X_0 e)^\dagger,\qquad -\tfrac12(X_0^2-s_2 I)e .
$$

These directions are orthogonal because $s_1=s_3=0$. The leading negative eigenvalue therefore comes from the off-diagonal block alone. Continuity of Hermitian eigenvalues gives

$$
 \frac{d+\ell}{G}=T^2 c^2\Delta^2
 \left(s_2+\tfrac14\sqrt{s_4-s_2^2}\right)+o(\Delta^2).
$$

The coefficient in parentheses is about 0.105879 for 53 levels and 0.105805 for 54. If $T=0$ the residual is identically zero. These are properties of the specified collision law, with no empirical inference about the physical source.

Run the following with NumPy. The program tests the extremizing projectors, the single-mode formula, finite-spread inequalities and convergence to the leading coefficient. Its 128 finite-window cases include a Gaussian and an asymmetric centered law. The spectral comparisons use floating point. The inequalities above follow analytically.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -I -B leakage.py
~~~

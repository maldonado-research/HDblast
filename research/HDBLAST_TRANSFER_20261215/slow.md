# How long does a weak scattering link need under dephasing?

[Resonant model](resonant.md) · [Checks](slow.py)

Consider the two equal conversions in the five-state model. Dephase the five individual occupation states at a fixed rate $\nu>0$ per unit exposure $x$. Start at state $0$ and compare a scattering link $\ell$ to zero scattering at the **same dephasing rate**. The daughter energy fraction $F_\ell=\langle N\rangle/2$ obeys

$$
 \boxed{\displaystyle
 \left|F_\ell(x)-F_0(x)-\frac{1-e^{-\kappa\ell^2 x}}{10}\right|
 \le K_\nu\ell^2,\qquad
 \kappa=\frac52\frac{\nu^2+2}{\nu(\nu^2+4)} .}
$$

The bound holds for **all** $x\ge0$. Constants are given below. The comparison cancels the short transient from the initial state. A small link needs exposure of order $1/\ell^2$ to have an appreciable effect at fixed $\nu$. The estimate allows either sign during the initial transient.

At $\nu=1$, $\ell=0.01$ and $x=10,000$, it guarantees a gain above **7.3 percentage points** in the mean daughter fraction. If instead the final exposure is uniformly distributed between zero and 10,000, the mean gain exceeds **4.4 percentage points**. These long exposures illustrate the time scale. The model supplies no microscopic estimate of a cosmological dephasing rate.

## Scaling limits

Let $p(x)$ be the probability of the redirected state $d$ and $p_*(x)=(1-e^{-\kappa\ell^2 x})/5$. We will show $|p-p_*|\le C_\nu\ell^2$. The four states accessible without scattering approach equal populations and $F_0\to1/2$. For $x\to\infty$, $\ell\to0$ and $\ell^2 x\to\tau$, this gives

$$
 p\to\frac{1-e^{-\kappa\tau}}5,\qquad
 F_\ell\to\frac35-\frac{e^{-\kappa\tau}}{10},\qquad
 \frac1x\int_0^x F_\ell(s)\,ds
 \to\frac35-\frac{1-e^{-\kappa\tau}}{10\kappa\tau}.
$$

Use the continuous endpoint values at zero or infinity. At fixed $\ell>0$ the limiting fraction is also $3/5$. Indeed the dephasing generator forces any undamped eigenmatrix to be diagonal by taking the real Hilbert–Schmidt inner product with that matrix. The remaining commutator must vanish, which makes all entries equal on the connected graph. The semigroup is norm contractive, excluding a Jordan block at zero. For $\ell=0$ the redirected state remains empty. These statements require $\nu>0$. The estimates are not uniform as $\nu$ approaches zero, and the coherent scaling in [the resonant calculation](resonant.md) is different.

## Proof of the uniform error bound

Use the order $(0,2,1,1',d)$, with $e$ the unit vector for state $2$ in the first four coordinates. Write

$$
 V=\begin{pmatrix}H&\ell e\\ \ell e^\dagger&0\end{pmatrix},
 \quad H=\begin{pmatrix}0&J\\J&0\end{pmatrix},\quad
 J=\begin{pmatrix}1&1\\1&1\end{pmatrix},\qquad
 \rho=\begin{pmatrix}R&y\\y^\dagger&p\end{pmatrix}.
$$

The equation is $\dot\rho=-i[V,\rho]+\nu(\operatorname{diag}\rho-\rho)$, where the diagonal projection is in this basis. Put $D=R-(1-p)I_4/4$ and $M=\nu I_4+iH$. Direct multiplication gives

$$
 p'=2\ell\operatorname{Im}(e^\dagger y),\qquad
 y'=-My+i\ell(R-pI_4)e.
$$

Because $\rho$ is a density matrix and $y(0)=0$, we have $\|R-pI_4\|_{\rm op}\le1$ and $\|y\|\le |\ell|/\nu$. The four-state traceless matrix $D$ follows the unperturbed four-state generator with an additional forcing equal to the traceless projection of $-i\ell(ey^\dagger-ye^\dagger)$. Its Hilbert–Schmidt norm is bounded by $2\ell^2/\nu$. Let $D_0$ denote the $\ell=0$ solution. If $h(x)$ bounds the unperturbed propagator norm on the traceless space and $B=\int_0^\infty h(s)ds$, then

$$
 \|D-D_0\|_{\rm HS}\le 2\ell^2B/\nu,\qquad
 \|D_0(x)\|_{\rm HS}\le (\sqrt3/2) h(x).
$$

The spectral weights of $e$ for $H$ are $1/2$ at zero and $1/4$ each at $\pm2$. Therefore
$\operatorname{Re}(e^\dagger M^{-1} e)=1/(2\nu)+\nu/[2(\nu^2+4)]=2\kappa/5$.
Solving the equation for $y$ algebraically while keeping its derivative gives the exact identity

$$
 p'=\kappa\ell^2(1/5-p)
    +2\ell^2\operatorname{Re}(e^\dagger M^{-1}De)-b',
 \qquad b=2\ell\operatorname{Im}(e^\dagger M^{-1}y).
$$

Convolve the last two terms with $e^{-\kappa\ell^2 x}$. Integration by parts bounds the $b'$ contribution by $2\sup|b|\le4\ell^2/\nu^2$. For $D_0$ use the integral bound, and for $D-D_0$ use the uniform bound and the integral of the exponential. This proves $|p-p_*|\le C_\nu\ell^2$ with

$$
 C_\nu=\frac4{\nu^2}+\frac{2B}{\nu}
 \left(\frac{\sqrt3}{2}+\frac{2}{\nu\kappa}\right),
 \qquad K_\nu=\frac{C_\nu}2+\frac{\sqrt2 B}{\nu}.
$$

The fraction estimate follows since $F_\ell=(1+p)/2+\operatorname{Tr}(\operatorname{diag}(-1,1,0,0)D)/2$. Averaging preserves the same error bound.

## Explicit decay estimate for the four-state generator

Use the Hilbert–Schmidt norm here. Split a traceless matrix into its diagonal part $a$ and off-diagonal part $b$. The commutator generator $-i[H,\cdot]$ is skew adjoint and has norm at most 4. Its diagonal-to-diagonal part vanishes. Thus the unforced system has the form

$$
 a'=-G^\dagger b,\qquad b'=Ga+(L-\nu I)b,\qquad
 L^\dagger=-L,\quad \|L\|\le4.
$$

The squared norm $\|Ga\|^2$ is twice the sum of $|a_i-a_j|^2$ over the four undirected edges of the complete bipartite graph with two vertices per side. Its graph Laplacian has eigenvalues $0,2,2,4$. On the traceless diagonal space $T=(G^\dagger G)^{-1}G^\dagger$ therefore has norm $1/2$. Put

$$
 \eta=\frac{16\nu}{28+\nu^2},\qquad
 E=\|a\|^2+\|b\|^2-\eta\operatorname{Re}\langle a,Tb\rangle .
$$

With $U=\|a\|^2+\|b\|^2$, we have $(1-\eta/4)U\le E\le(1+\eta/4)U$. Differentiating and using that $GT$ is an orthogonal projector and $\|T(L-\nu I)\|\le\sqrt{16+\nu^2}/2$ gives

$$
 E'\le -\frac{\eta}{2}\|a\|^2-
 [2\nu-\eta(3+\nu^2/8)]\|b\|^2=-\frac\eta2 U.
$$

The mixed term used $2uv\le u^2+v^2$. Integration supplies the claimed bound

$$
 h(x)=\sqrt{\frac{4+\eta}{4-\eta}} e^{-\eta x/(4+\eta)},\qquad
 B=\sqrt{\frac{4+\eta}{4-\eta}}\frac{4+\eta}{\eta}.
$$

At $\nu=1$ these constants give $B<9.9$, $C_\nu<48$ and $K_\nu<39$. Run `python3 -I -B slow.py` to check the quoted margins with rational arithmetic and compare the formulas to propagation of the full density matrix.

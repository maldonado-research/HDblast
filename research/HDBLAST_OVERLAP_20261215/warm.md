# Keeping the loss of free energy under control

[Study guide](README.md) · [Cold limit](cold.md) · [Fermionic thermal symmetry](fock.md) · [Checks](warm.py)

A warm bath can return energy to the heavy particles. A useful stronger test asks whether the particles supply nonnegative power whenever the occupation exceeds the thermal covariance in matrix order, and receive it in the opposite case. This property does not follow from thermal stationarity alone. Here we construct a rate matrix that passes the test while retaining off-diagonal couplings. We then bound its effect on the expansion argument.

## 1. Construction

At $T>0$ set $f_i=(1+e^{h_i/T})^{-1}$, $g_i=1-f_i$, $d_i=\sqrt{f_i g_i}$ and $h_i>0$. Start from any Hermitian $X\succeq0$. Let

$$
 A=\sqrt f\,X\sqrt f,\qquad B=\sqrt g\,X\sqrt g,\qquad R=A+B,
 \qquad iH_{ij}=\frac{R_{ij}}{2}\frac{d_i-d_j}{d_i+d_j}.
$$

The real antisymmetric ratio makes $H$ Hermitian. The diagonal rates are unchanged, $R_{ii}=X_{ii}$. Define $L=R/2+iH$, so $L_{ij}=d_i R_{ij}/(d_i+d_j)$, and evolve

$$
 \dot F=-i[h,F]+A-LF-FL^\dagger.
$$

The two sources are positive and $Lf+fL^\dagger=A$. Indeed
$A_{ij}=e^{-(h_i+h_j)/(2T)}B_{ij}$ and
$(d_i f_j+f_i d_j)/(d_i+d_j)=1/(1+e^{(h_i+h_j)/(2T)})$.
The [relative entropy argument](stress.md) for the doubled covariance applies with $V_t=\exp[-(ih+L)t]$ since $L+L^\dagger=R$.

## 2. Split energy and the cold limit

Here power means the rate at which heavy particles supply energy to the bath. The full collision power is $\operatorname{tr}[W(F-f)]$ with

$$
 W=L^\dagger h+hL,\qquad
 W_{ij}=R_{ij}\frac{h_i d_i+h_jd_j}{d_i+d_j}.
$$

For any seed $\Gamma\succeq0$, the choice
$$
 \boxed{X=\Gamma\circ K(h),\qquad K(h)_{ij}=\frac{2\sqrt{h_i h_j}}{h_i+h_j}}
$$
suffices simultaneously for the full power $W\succeq0$ and the power computed without the coherent correction $\{h,R\}/2\succeq0$. The second conclusion follows immediately from $R=X\circ C$ where $C_{ij}=\sqrt{f_i f_j}+\sqrt{g_i g_j}$ is a Gram kernel. We give a proof for the first conclusion because the extra commutator in $W$ has no fixed sign by itself.

### A positive-real interpolation argument

Write $x=h_i/(2T)$, $y=h_j/(2T)$. Then $d_i=1/(2\cosh x)$ and $C_{ij}=\cosh[(x+y)/2]/\sqrt{\cosh x\cosh y}$. Substitution yields
$$
 W_{ij}=\Gamma_{ij}\,r(x)r(y)
 \frac{u(x)+u(y)}{(x+y)\cosh[(x-y)/2]},
 \quad r(x)=\sqrt{\frac{2T x^3}{\cosh x}},\quad u(x)=\frac{\cosh x}{x}.
$$

The last kernel factors into
$$
 \frac{u(x)+u(y)}{\sinh x+\sinh y}
 \cdot\frac{2\sinh[(x+y)/2]}{x+y}.
$$

The second factor is $\int_{-1/2}^{1/2}e^{t x}e^{t y}\,dt$. For the first factor, consider the strip $\Re z>0$, $|\Im z|<\pi/2$. The map $z\mapsto\sinh z$ maps this strip conformally onto the right half-plane. Indeed, for a desired value $a+ib$, $a>0$, solve $a^2/\sinh^2 p+b^2/\cosh^2 p=1$ for the unique $p>0$. Then $\cos q=a/\sinh p$ and $\sin q=b/\cosh p$ determine a unique $|q|<\pi/2$, and $\cosh(p+iq)$ never vanishes there. For $z=p+iq$ in this strip,
$$
 \Re u(z)=\frac{p\cosh p\cos q+q\sinh p\sin q}{p^2+q^2}>0 .
$$
Consequently $V(w)=u(\operatorname{arsinh}w)$ is a holomorphic self-map of the right half-plane. The positive-real Pick kernel
$$
 \frac{V(w)+\overline{V(w')}}{w+\bar w'}
$$
is positive semidefinite. Taking $w=\sinh x$ and $w'=\sinh y$ proves the claim.

One proof of the kernel fact uses the Cayley transform $\zeta=(w-1)/(w+1)$ and $\varphi(\zeta)=(V(w)-1)/(V(w)+1)$. The disk kernel $(1-\varphi(\zeta)\overline{\varphi(\xi)})/(1-\zeta\bar\xi)$ is positive semidefinite for $|\varphi|\le1$. Multiplication by $\varphi$ is a contraction on the Hardy space of square-summable Taylor coefficients, by Parseval on each smaller circle followed by the radial limit. Applying $I-M_\varphi M_\varphi^\dagger\succeq0$ to the evaluation vectors with coefficients $1,\bar\zeta,\bar\zeta^2,\ldots$ gives the displayed disk kernel. The inverse Cayley transform changes that kernel only by diagonal congruence.

Combining the two positive kernels, diagonal scaling and Schur multiplication by $\Gamma$ proves $W\succeq0$ at every temperature. Among fixed Schur factors on arbitrary seeds, this factor saturates every two-dimensional minor bound of the separate cold loss test. This does not establish optimality under only the corrected full power constraint.

### A different choice when only full power matters

Put $M_{ij}=C_{ij}(h_i d_i+h_j d_j)/[(d_i+d_j)\sqrt{h_i h_j}]$. This real symmetric matrix has unit diagonal. Choose $\alpha=1/[1+\max(0,-\lambda_{\min}(M))]$ and $X=\Gamma\circ[(1-\alpha)I+\alpha\mathbf1\mathbf1^T]$. Then
$$
 W=\sqrt h\,\big(\Gamma\circ[(1-\alpha)I+\alpha M]\big)\sqrt h\succeq0.
$$
The addition of the diagonal term shifts the least eigenvalue to zero when necessary. This is the largest common off-diagonal retention factor in $[0,1]$ guaranteeing the power test for every seed, because the all-ones seed tests the bracket itself. This choice concerns the full collision power including the coherent correction.

For fixed $X$ and fixed positive energies, $A\to0$, $R\to X$ and $W_{ij}\to X_{ij}\min(h_i,h_j)$ as $T\downarrow0$. This limiting energy matrix is positive for every positive $X$, since $\min(h_i,h_j)$ is a Gram kernel of indicators of $[0,h_i]$. In this last construction $M$ thus tends to the normalized positive kernel $\min(h_i,h_j)/\sqrt{h_i h_j}$, so $\alpha\to1$ by continuity and $X\to\Gamma$. For distinct energies those indicator functions are linearly independent, and $\alpha=1$ throughout some cold interval. The correction tends to $2iH_{ij}=\operatorname{sign}(h_j-h_i)X_{ij}$. The order of the degeneracy and zero-temperature limits matters. This construction changes the collision physics. It is a mathematical existence result, without a microscopic derivation or claim of novelty.


## 3. When can this generator be used in an expansion bound?

Use the first choice $X=\Gamma\circ K(h)$ with coherent seed $\Gamma=Gvv^\dagger$, $G>0$, $\|v\|=1$, $P=vv^\dagger$, $Q=I-P$ and $\sigma=\|Qhv\|$. Thus $R=G(P\circ C_{\rm eff})$, $C_{\rm eff}=K(h)\circ C$. Here $H$ denotes the coherent correction called $K$ in [the cold calculation](cold.md). Use $h_{\min}=\min_i h_i>0$.

First bound the dissipative part. Put $z^2=\operatorname{tr}(QR)/G$. Each normalized vector $w$ in a positive decomposition of $R/G$ contributes at most $(z_w+z_w^2)/2$ to the absolute projected rate before multiplication by $G$, where $z_w=\|Qw\|$. This follows from the two eigenvalues of the anticommutator with $Q$ and $0\preceq A\preceq R$ as in [the expansion proof](expansion.md). Averaging gives at most $z$ by Cauchy–Schwarz. No common eigenbasis for gain and loss is needed.

Write $\sqrt{f_i}=\sin\alpha_i$, $\sqrt{g_i}=\cos\alpha_i$. Then $|\alpha'(h)|=\sqrt{f(1-f)}/(2T)\le1/(4T)$. The other factor is $\operatorname{sech}[(\log h_i-\log h_j)/2]$. Since $1-\operatorname{sech}x\le x^2/2$ (integrate its derivative), and $1-\cos x\le x^2/2$,
$$
 z^2=\sum_{ij}|v_i|^2|v_j|^2(1-C_{{\rm eff},ij})
 \le \sigma^2\left(\frac{1}{16T^2}+\frac{1}{4h_{\min}^2}\right).
$$
Here the weighted sum of squared gaps equals twice the variance. Next, the coherent correction contains $\tanh[(\log d_i-\log d_j)/2]$, with $|(\log d)'|\le1/(2T)$. Hence
$$
 |H_{ij}|\le G|v_i v_j|\frac{|h_i-h_j|}{8T},\qquad
 \|QHv\|\le\|H\|_{\rm F}\le\frac{G\sigma}{4\sqrt2 T}.
$$
The projected commutator on any Pauli-allowed state is bounded by $\|QHv\|$. Adding the free commutator therefore gives the same rate bound as the one used in the [split-energy proof](split.md) if the resolution cap used there bounds
$$
 B_{\rm eff}=5G\left(\sqrt{\frac{1}{16T^2}+\frac{1}{4h_{\min}^2}}+\frac{1}{4\sqrt2 T}\right)
$$
throughout the relevant history. Use the same moving $v$, production assumptions and free stress as in that proof. This criterion controls projected transfer directly. It does not assert a rectangular time window for the generator.

For example, take the [lab widths](../HDBLAST_MIXING_BOUND_20261215/rotation.md) $\gamma_j=\eta\mu^2r_j^2/h_j$ and $v_j=\sqrt{\gamma_j/G}$ with $G=\sum_j\gamma_j$. For $\eta=10^{-4}$, $\mu=0.01$ and $\Delta\le10^{-4}$, even a block of size 54 has $G\le54\eta\mu(1+\Delta/2)$ and $h_{\min}\ge0.0099995$. In these units $T\ge0.002$ suffices for $B_{\rm eff}<0.061$. This controls a **warm interval only**. The criterion diverges for a fixed nonzero rate as the bath empties. The [initial estimate](initial_bound.md) and [cooling argument](cooling.md) handle the cold interval separately for one model starting from vacuum.

Run **python3 -I -B warm.py** for the kernel identities, six tests on the full three-mode operator space and the projected rate checks. All examples use a specified mathematical generator. There is no measurement of a cosmic temperature here.

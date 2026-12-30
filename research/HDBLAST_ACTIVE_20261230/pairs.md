# When does uncertainty about the start time erase detectable entanglement?

[Study](README.md) · [State matrices and certificates](pairs.csv) · [Projection](pairs.py) · [Exact check](jitter.py) · [Independent check](verify.py)

The release couples all four levels to the same quantum pump. Does the field retain correlations that no classical mixture of product states can reproduce? Test levels 2 and 4 immediately after release, **before** the weak probe. Keep their physical radial vacuum and first singlet pair. This local filter produces two qubits. A negative partial transpose after filtering also proves entanglement before filtering. The converse need not hold.

**The recorded two-qubit states are entangled even in the control.** An unknown fixed delay changes local phases and leaves entanglement invariant. If the delay varies between trials and its value is discarded, we average the density matrices. The answer then depends on the spread. We can bound the first support width where any delay law could make the selected two qubits separable, without assuming a Gaussian or uniform law.

## Project in physical coordinates

Each multiplet of dimension $2D=n^2$ has free number $N_n$ and free frequency $n$. Its first singlet pair is $\sum_i (b_i^\dagger)^2 |0\rangle/(2\sqrt D)$. For reference frequency $f$, write $b_i=\alpha a_i+\beta a_i^\dagger$ with $\alpha,\beta=(\sqrt{n/f}\pm\sqrt{f/n})/2$ respectively. Solving $b_i|0\rangle=0$ gives radial coefficients

$$
 c_j=\alpha^{-D}(-\beta/\alpha)^j
       \sqrt{\frac{\Gamma(j+D)}{\Gamma(D) j!}}.
$$

Apply the physical pair creator using the [radial matrix](high.md), keeping one extra vacuum term before truncation. Take both local overlaps with the full released vector, then trace the pump and levels 1 and 3. The two projectors commute with free evolution. The [independent calculation](verify.py) integrates normalized generalized Laguerre wavefunctions in position space, with sign $(-1)^j$ and weight $x^{D-1}e^{-x}$ for $x=(f+n)r^2/2$. It checks the overlaps for each basis and can repeat the full contraction.

In [pairs.csv](pairs.csv), the upper triangle rIJr and rIJi stores real and imaginary parts of the **unnormalized** density $R$ in order $00,01,10,11$. Its trace **prob** is the chance both projections succeed. It is constant in time. The partial transpose on level 4 is $B_{ij,kl}=R_{il,kj}$. Its smallest eigenvalue is **minimum**. For two qubits, positivity of this matrix is equivalent to separability by [Peres](https://arxiv.org/abs/quant-ph/9604005) and the [Horodeckis](https://arxiv.org/abs/quant-ph/9605038). Normalizing by a positive trace preserves every sign.

## A sharp test over all delay distributions

The four selected free energies are $(0,8,4,12)$. Partial transpose conjugates the second local rotation. Thus at delay $t$

$$
 B(t)_{ij}=B_{ij}\exp[i(\nu_j-\nu_i)t],\qquad \nu=(0,-8,4,-4),
$$

now with flattened indices. A common translation conjugates every $B(t)$ by the same unitary, so take the support interval to be $[0,w]$. Define $w_*$ as the infimum of widths admitting a probability measure with $\int B(t)\,d\mu(t)\succeq0$. This definition allows point masses. The feasible sets grow with width.

* **Lower bound.** For $a=$ **lo**, the saved vector $u$ (columns uIr and uIi) has $u^\dagger B(t)u<0$ everywhere on $[0,a]$. Integration preserves strict negativity for every distribution on that interval.
* **Upper bound.** For $b=$ **hi**, the matrix $p B(0)+(1-p)B(b)$ is strictly positive for the listed **p**. A random choice between these two times makes the filtered state separable. This construction is feasible for all larger support allowances.

Hence $a<w_*\le b$ by continuity and strictness. We found candidates numerically by solving for a zero lowest eigenvalue in the endpoint mixture and zero derivative with respect to $p$. At the slightly smaller width we adjusted $p$ until the lowest eigenvector has equal endpoint readings. The proof needs only the inequalities above. It makes no assumption about which law first achieves separability in general.

## What the rational checks guarantee

[The checker](jitter.py) treats the saved decimal entries as rational. It verifies the state is positive with trace in $(0,1]$, brackets the listed minimum to $10^{-12}$ and checks strict matrix positivity by eliminating pivots of the real symmetric representation. For phases it uses Taylor degree $K=24$. At real argument $s$, the complex remainder has modulus at most $|s|^{K+1}/(K+1)!$ by the integral remainder. Multiplying by the sum of absolute real and imaginary parts of the prefactor safely bounds each term.

For $t=ax$ write the resulting real witness polynomial as $\sum_k c_k x^k$. Each Bernstein coefficient at degree $K$ is $\sum_{k\le j}c_k\binom jk/\binom Kk$. Adding the total absolute remainder to every coefficient bounds the exact witness from above by a convex combination. Every resulting coefficient is below $-10^{-9}\|u\|^2$. At the upper endpoint the maximum absolute row sum of the remainder bounds its spectral norm. Subtracting this bound and $10^{-9}$ from the approximate mixture diagonal retains strict positivity.

These two tests tolerate any physical perturbation of $R$ of Frobenius norm at most $10^{-9}$. Partial transpose and local phases preserve that norm and averaging cannot increase it. This is a rounding allowance. The numerical launch error has no such bound.

**A larger margin is available for a narrower spread.** The same controls show

$$
 u^\dagger B(ax)u/\|u\|^2\le -0.0038 x(1-x)
$$

using the Bernstein coefficients $j(K-j)/[K(K-1)]$ of $x(1-x)$. Since $0.84a>0.04$ on every row, translate an interval of width 0.04 into $0.08\le x\le0.92$. The magnitude is then at least 0.00027968. Even a Frobenius error of 0.00027 in the unnormalized projection preserves this negative witness. This is a sufficient tolerance for the stated input matrices. It cannot compensate for a different pump Hamiltonian or an unmodeled bath.

The bracket width of about $2\times10^{-7}$ describes a mathematical optimization on each supplied matrix. The results **vary across launch grids**. These figures should never be quoted as precision estimates for the physical shell. The [15-phase measurement](high.md) probes a different moment. Obtaining this two-qubit matrix experimentally would require local projections and phase-sensitive tomography or an equivalent witness measurement. Neither measurement has been demonstrated on a cosmological shell.

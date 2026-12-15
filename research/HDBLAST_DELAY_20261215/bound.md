# A finite-time bound on occupation through one local contact

[Overview and numerical examples](README.md) · [Two-mode limit](short.md) · [Several contacts](multi.md) · [Expansion](expansion.md)

A single direction can be filled almost instantly if the coupling is strong enough. Filling many independent directions still takes time. For an angular frequency band of width $W$ followed for time $T$, the sharp leading capacity in this model is $WT/(2\pi)$ pairs per unit donor filling. Below, a finite-size inequality gives a necessary waiting time for **each target count**, without a weak-coupling or random-phase approximation.

## What can be counted

Use the [matched sector](../HDBLAST_SHARED_20261215/shell.md) in a finite box and put $\hbar=1$. Each lepton mode $c_j$ has its own boson partner $b_j$. Retain creation and annihilation of matched pairs, starting from empty daughters. Then $n_{b_j}=n_{c_j}=0$ or $1$ on accessible basis states. There, $b_j^\dagger c_j^\dagger$ and its adjoint create and remove a pair with unit matrix element and obey canonical fermion anticommutation rules. Distinct pairs have distinct constituents. A donor is another fermion. Its conversion to a pair is quadratic and number preserving in these variables. One unit counts one **pair**, or one remaining donor.

Select $K$ pair labels. On the one-particle space of these labels and all remaining modes assume the Hamiltonian
$$
 h(t)=\begin{pmatrix}\Omega & u g(t)^\dagger\\
 g(t)u^\dagger & h_{\rm ext}(t)\end{pmatrix},
 \qquad \|u\|=1,\qquad
 \omega_{\max}(\Omega)-\omega_{\min}(\Omega)\le W .
$$
Here $\Omega$ is fixed Hermitian, with eigenvalues the summed pair frequencies. Only the single fixed vector $u$ communicates with the exterior. Donor mixing, arbitrary time profiles, reverse transfer and access to other bands are allowed. Use piecewise continuous controls of any finite strength. Impulses are ordered limits of short pulses. No work budget is imposed. In the interaction picture the coupled combination is $e^{i\Omega t}u$.

Take the initial covariance $C_{ij}=\langle a_j^\dagger a_i\rangle$ with $0\le C(0)\le f I$, $0<f\le1$, and empty selected band. Independent donors with fillings at most $f$ suffice. $C$ evolves by unitary conjugation. Call its compression to the selected band divided by $f$ the matrix $A(t)$. Then $0\le A\le I$ and
$$
 S=\operatorname{Tr} A(T)=\mathbb E[m_{\rm band}]/f,\qquad x=WT/(2\pi).
$$
This is a bound on the mean. It imposes no per-shot cutoff below $K$. It applies to an evolving coherent state without requiring a Gaussian ansatz. Independent daughter scattering or reuse of one constituent in another pair can invalidate the reduction.

## Path inequality

For $0\le s\le K$, let $H_s$ be the real symmetric $K$-site path with zero diagonal and link $j$ equal to $\sqrt{(s-j)_+}$, $j=1,\ldots,K-1$, where $v_+=\max(v,0)$. Then
$$
 \boxed{\lambda_{\max}(H_S)\le 2\sqrt{x}} .
$$
For an integer target $2\le m\le S$, reverse the first $m$ sites of $H_m$. Its successive links are $\sqrt j$. Expanding the characteristic determinant gives $p_0=1$, $p_1=z$, $p_{j+1}=zp_j-jp_{j-1}$. Thus $p_m$ is the probabilists' Hermite polynomial. Writing $\zeta_m$ for its largest zero, monotonicity of the Rayleigh quotient on nonnegative vectors gives $x\ge\zeta_m^2/4$.

| Target $m$ | Necessary $x$ from the path, approximately | Sufficient $x$ with designed energies and ideal swaps |
|---:|---:|---:|
| 2 | 0.250000 | 0.500000 |
| 4 | 1.362372 | 2.250000 |
| 8 | 4.294318 | 6.125000 |
| 16 | 10.992136 | 14.062500 |
| 32 | 25.388612 | 30.031250 |
| 64 | 55.399634 | 62.015625 |

The gap is real uncertainty in the optimal time for this class of controls. For $m=2$ in exactly two modes, the [short-time result](short.md) closes it at $x=1/2$.

### Proof

**Count what must cross each cut.** Orthonormalize $u,\Omega u,\Omega^2u,\ldots$ until the span stops growing at dimension $D\le K$. The unused orthogonal complement is invariant and stays empty. Hermiticity makes the restriction of $\Omega$ tridiagonal in this basis, since acting on the first $j$ vectors reaches at most the first $j+1$. Choose phases to make each link $\beta_j>0$. Only site 1 has direct access to the exterior. Write $R_j=\sum_{k>j} A_{kk}$ on this chain. The commutator equation gives
$$
 \dot R_j=2\beta_j\operatorname{Im} A_{j,j+1},\quad
 R_j(0)=0,\qquad R_j(T)\ge(S-j)_+ .
$$
The last inequality follows because each diagonal occupation is at most one. Instantaneous contacts leave all these tails unchanged.

**Bound all currents together.** For any real nonnegative test vector $v$ on the $D$ sites put $w_j=v_j v_{j+1}$. The weighted sum $\sum_j w_j\dot R_j/\beta_j$ equals $\operatorname{Tr}(J A)$, where $J_{j,j+1}=i w_j$, the lower entries are their conjugates and the diagonal vanishes. A diagonal change of phase turns $J$ into $V B V$, with $V=\operatorname{diag}(v)$ extended by zeros and $B$ the unit-link adjacency on the infinite line. Rotate $A$ by the same phase and extend by zeros. Since $B\le B_+$ and $0\le A\le I$, the sum is bounded by
$$
 \operatorname{Tr}(V B_+ V)=\frac{2}{\pi}\|v\|^2,\qquad
 (B_+)_{jj}=\frac1{2\pi}\int_{-\pi}^{\pi}(2\cos k)_+\,dk .
$$
Integration now gives $\sum_j w_j(S-j)_+/\beta_j\le (2T/\pi)\|v\|^2$. Individual currents may run in either direction.

**Use the width once.** The quadratic forms of $\Omega$ on $v$ and on $((-1)^j v_j)_j$ differ by $4\sum_j w_j\beta_j$, at most $W\|v\|^2$. Cauchy–Schwarz therefore yields
$$
 \sum_j w_j\sqrt{(S-j)_+}\le
 \left(\sum_j w_j\beta_j\right)^{1/2}
 \left(\sum_j w_j(S-j)_+/\beta_j\right)^{1/2}
 \le\sqrt{x}\,\|v\|^2 .
$$
The left side is half the quadratic form of $H_S$ on this support. Taking absolute values of vector entries can only increase that form, and $S\le D$ leaves all other links zero. This proves the assertion, including $D=1$.

### Sharp leading rate

For any integer $L\ge2$, testing on the first $L$ sites with $v_j=\sin(\pi j/(L+1))$ gives
$$
 S\le L-1+x\sec^2(\pi/(L+1)).
$$
Indeed, for $S>L-1$ all first $L-1$ links are at least $\sqrt{S-L+1}$ and the unit path has top eigenvalue $2\cos(\pi/(L+1))$. Otherwise the claim is immediate, including $L>K$. Taking $L$ near $(2\pi^2 x)^{1/3}$ for large $x$ gives $S\le x+O(1+x^{1/3})$.

To attain the leading coefficient choose $m$ energies equally spaced by $W/(m-1)$ and equal weights. Apply $m$ complete swaps with fresh filled donors at intervals $2\pi(m-1)/(mW)$. The rotated directions are the columns of a discrete Fourier matrix up to phases. Each swap fills a new direction. This gives $S=m$ at $x=(m-1)^2/m$. The sharp large-$x$ coefficient concerns families with growing supply and dimension. A fixed finite band of $K$ labels always saturates at or below $K$.

### Reproducing the finite cap

[delay.py](delay.py) uses $x=n/4$ and candidate $S=s/M$ with integers $n,s$ and $M=10^8$. For $n>0$ scale the order-$j$ leading determinant of $\sqrt n I-H_{s/M}$ by $(M\sqrt n)^j$. The recurrence on the connected part is
$$
 D_0=1,\qquad D_1=nM,\qquad
 D_{j+1}=nM[D_j-(s-jM)D_{j-1}].
$$
Positive semidefiniteness requires strictly positive proper leading minors on the connected part and a nonnegative last one. Elimination proves sufficiency, and an intermediate zero after positive pivots forces a negative next minor. Remaining isolated vertices are harmless. At $n=0$ only $S\le1$ is allowed. Bisection returns the first failing grid value, within $10^{-8}$ above the exact limit, or $K$ if feasible. The displayed cap also includes $1+\min(\pi x,(\pi x)^2)$ from the [moving projector bound](expansion.md), rounding upward. Both are necessary inequalities. [independent.py](independent.py) checks them against a direct eigensolver and reconstructs the pulse counts from pairwise overlaps.

## Can a source with bounded strength reach the same rate?

Yes, with an appropriately prepared reservoir. A useful check comes from the known [domain wall in a free fermion chain](https://arxiv.org/abs/1901.07228). Place donors on sites at and left of the origin, all filled. Let the selected empty band be the right half. Give both halves nearest-neighbor hopping $b=W/4>0$, join them once with the same hopping, and keep that coupling constant. A common energy shift can make all energies positive. The right half in its energy basis is a band of width at most $W$ with one contact through its endpoint vector. The coupling norm is independent of the duration. The energy weights in this example differ from those of the flat pulse sequence.

On the full infinite line the propagator over distance $d$ has modulus $|J_d(z)|$, $z=2bT$, by Fourier transformation of the dispersion $2b\cos k$. Here $J_d$ is a Bessel function of the first kind. There are $d$ pairs of starting and ending sites that cross the cut at distance $d$. Hence
$$
 S_\infty=\sum_{d\ge1} d J_d(z)^2
 =\frac{z^2}{2}(J_0^2+J_1^2)-\frac z2J_0J_1
 =\frac z\pi+O(1)=x+O(1).
$$
For the identity differentiate both sides using $2J_d'=J_{d-1}-J_{d+1}$. Both derivatives equal $\sum_{d\ge0}J_dJ_{d+1}=z(J_0^2+J_1^2)/2$. The last equality telescopes by differencing $(z/2)(J_d^2+J_{d+1}^2)-dJ_dJ_{d+1}$ at consecutive orders using the three-term recurrence. The expressions vanish at zero and the sums converge locally uniformly by the factorial series. The final estimate follows from fixed-order large-argument Bessel asymptotics.

For any fixed $T$, finite open chains with the cut in the middle approach this value as both lengths grow. Each fixed matrix element converges by the power series for the propagator, since walks of fixed length eventually never see a boundary. At distance $d$ the amplitude is bounded by $\sum_{n\ge d} z^n/n!$ because no shorter walk contributes and the centered Hamiltonian has norm at most $2b$. Its square times $d$ is summable. This justifies the limit of the crossing sum and allows a finite approximation at every increasing horizon. A fixed finite chain eventually feels its boundaries. [chain.py](chain.py) compares the closed form, a truncated Bessel sum and a finite sine-transform propagation. Preparing such a donor reservoir remains an assumption.

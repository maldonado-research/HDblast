# When does a weakening source stop short of equilibrium?

[Study guide](README.md) · [Return model and references](returntest.md) · [Reproduction](dilution.py)

Return all $D$ degenerate fermion slots after each encounter. Retain coherent mixing by the same one-particle unitary $R$. Fresh donors arrive with independent occupation probability $0<f\le1$. Initially the slots and the shared boson are empty. Assume the orbit of the coupled slot $e_0$ spans all $D$ modes. Otherwise restrict to the accessible span for this empty input.

Take a sequence of positive, decreasing rotation angles

$$
 \theta_n=\frac{\pi}{64}\left(1+\frac{n-1}{100}\right)^{-p},
 \qquad t_n=\theta_n^2,\qquad n=1,2,\ldots,\qquad p>0 .
$$

**For any fixed finite $D$, the state approaches the constrained Bernoulli equilibrium if and only if $p\le1/2$.** At $f=1$ equilibrium means full slots. For $p>1/2$ the state starting from vacuum stays a positive trace distance away at late times. The distinction comes from the sum of the squared angles. It concerns infinitely many prepared donors and the ideal sequence of rotations. It is separate from the finite clock accuracy estimate.

## How large is the effect?

Take the signed matrix $SG$ from the [three-slot experiment](returntest.md). The entries are numerical mean boson counts after 1,000 encounters.

| Donor filling | Constant angle | $p=1/4$ | $p=1/2$ | $p=3/4$ | $p=1$ | Equilibrium mean |
|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.915034 | 0.508020 | 0.278984 | 0.165995 | 0.109054 | 1.5 |
| 1 | 2.083262 | 1.130936 | 0.598679 | 0.347501 | 0.225050 | 3 |

At the critical exponent, convergence can be very slow. For $p=3/4$ the mean has a useful bound for **every** encounter number, every return unitary and any number of slots. Given count $m$, an increase has probability at most $f t_n(m+1)$ and a decrease only lowers the mean. Iterating from empty gives

$$
 \mathbb E m_N\le\exp\!\left(f\sum_{n\le N}t_n\right)-1,\qquad
 \sum_{n\ge1}t_n\le(\pi/64)^2[1+100/(2p-1)]\quad (p>1/2).
$$

The second inequality follows by integral comparison. At $p=3/4$ the mean stays below 0.624 at full filling and below 0.275 at half filling, even given infinitely many encounters. This upper bound also applies to the unbounded fresh-output sequence with the same angular schedule.

One possible motivation is to assume that a matrix element scales as the inverse square root of a physical volume, at fixed encounter duration. If the linear scale grows as $(1+(n-1)/100)^\alpha$, this prescription gives $p=3\alpha/2$, hence a boundary at $\alpha=1/3$. A radiation-like power $\alpha=1/2$ would give the example $p=3/4$. These are conditional translations. Mode redshift, resonance, donor supply, coherence, encounter spacing, phase space growth and coupling normalization would all need a physical derivation before applying the threshold to an expanding universe.

## 1. A finite sum leaves memory

Use the constrained space where the boson count equals total slot number $M$. Let $\sigma$ be the diagonal state with weight $f^m(1-f)^{D-m}$ per occupied subset of size $m$, with the all-filled limit for $f=1$. The donor and slots together have weights depending only on total fermion number. The collision preserves that number and the rotation preserves $M$, so $\sigma$ is invariant for every angle.

Write $d_n=\frac12\|\rho_n-\sigma\|_1$. The bare interaction generator without its angle has operator norm $\sqrt D$, from its two-state blocks. For Hermitian input differences, after adjoining a diagonal donor and tracing it out the first derivative at angle zero vanishes. It is off diagonal in the donor. The second derivative is a traced double commutator whose trace norm is at most $4D$ times the input trace norm. Integrating twice and using unitary invariance for the subsequent rotation gives

$$
 d_n\ge (1-2D t_n)d_{n-1}.
$$

Starting empty, at step $D-1$ it is impossible for all slots to be full. Hence $d_{D-1}\ge f^D$. For $p>1/2$ and $n\ge D$,

$$
 2D t_n\le 2(\pi/64)^2\frac{100D}{D+99}<0.482 .
$$

The product $\prod_{n=D}^\infty(1-2D t_n)$ is strictly positive since the sum of the deficits is finite. This proves the nonconvergence statement even if some early rotations were singular. For $D=3,p=3/4$, the bound can start immediately. The full product from $n=1$ exceeds 0.052 by $\log(1-x)\ge-x/(1-x)$ and the sum estimate. This is a multiplier of the initial trace distance. It need not bound the distance of a single reduced count distribution.

## 2. A divergent sum erases memory at partial filling

For $0<f<1$ work with the faithful weighted norm $\|X\|_\sigma^2=\mathrm{Tr}(\sigma X^\dagger X)$ on number-preserving observables. Write $V=\Gamma(R)$ for the rotation of Fock space and $\mathcal R X=V^\dagger X V$. Each dual step is $C_t\mathcal R$, where $C_t$ is the bare collision in the Heisenberg picture. It is unital, preserves the expectation under $\sigma$ and is contractive in this norm by the Schwarz inequality.

Expanding the cosine and sine donor blocks in [the return model](returntest.md) gives $C_t=I+t\mathcal L+O(t^2)$ in finite dimension. With $c$ the annihilation operator at slot zero,

$$
 J_-=\sqrt{1-f}\,c\sqrt M,\qquad
 J_+=\sqrt f\,c^\dagger\sqrt{M+1},\qquad
 \mathcal L(X)=\sum_{\pm}\left[J_\pm^\dagger X J_\pm-\tfrac12\{J_\pm^\dagger J_\pm,X\}\right].
$$

The jump terms start at order $t$ because donor populations are diagonal. Expanding the norm and using $\mathrm{Tr}(\sigma\mathcal L(X^\dagger X))=0$ gives

$$
 \|X\|_\sigma^2-\|C_tX\|_\sigma^2
 =t\,\mathcal E(X)+O(t^2)\|X\|_\sigma^2,
 \qquad \mathcal E(X)=\sum_\pm\|[J_\pm,X]\|_\sigma^2 .
$$

Consider a block of $D$ consecutive steps starting at $n$. Its dual acts from the last step back to the first. Since $t_{n+j}/t_n\to1$ for fixed $j$, summing the losses gives

$$
 \|X\|_\sigma^2-\|(C_{t_n}\mathcal R)\cdots(C_{t_{n+D-1}}\mathcal R)X\|_\sigma^2
 =t_n\sum_{j=1}^D\mathcal E(\mathcal R^jX)+o(t_n)\|X\|_\sigma^2 .
$$

The remainder is uniform on the unit sphere. Each intermediate observable differs from the freely rotated one by $O(t_n)\|X\|_\sigma$ for fixed $D$. To make every term vanish, each rotated observable must commute with both jumps. On number-preserving observables the square-root factors cancel on each nonzero transition, so the observable must commute with creation and annihilation on the entire orbit. The first $D$ rotated vectors span by cyclicity. The fermion algebra then forces $X$ to be scalar.

By compactness the sum has a strictly positive minimum $g$ on the centered unit sphere $\mathrm{Tr}(\sigma X)=0$. For all sufficiently late blocks the squared contraction factor there is at most $1-g t_n/2$. When $p\le1/2$, the sum of $t_n$ over the starts of disjoint blocks diverges. Their product of contraction factors vanishes. This proves convergence of the states from empty, by finite-dimensional duality.

## 3. Full donors and no inverse reaction

For $f=1$, define the hole count $H=D-M$ and the projector $q=1-c^\dagger c$ onto an empty coupled slot. In each block let $r_*$ be the minimum of $\sin^2(\theta_j\sqrt k)$ over the block's $D$ encounters and $1\le k\le D$. Let $F_j=V[I-q(1-\cos(\theta_j\sqrt{M+1}))]$ be a no-birth operator. Write $v_0=v$ for a normalized input and $v_u$ for its unnormalized evolution through the first $u$ such operators in the block.

The probability of a birth during the block is at least $r_*\sum_{u=0}^{D-1}\|qv_u\|^2$ by summing first-birth probabilities. Telescoping gives

$$
 \|qV^u v\|\le\|qv_u\|+2\sum_{b<u}\|qv_b\|.
$$

The triangular coefficient matrix has row and column sums at most $2D-1$, hence operator norm at most $2D-1$. Let $a>0$ be the smallest eigenvalue of $\sum_{u=0}^{D-1}R^{-u}|e_0\rangle\langle e_0|R^u$. Its positivity follows from cyclicity. Diagonalizing this one-particle matrix shows $\sum_u\|qV^u v\|^2\ge a\langle H\rangle_v$, since it weights the hole occupations by its eigenvalues. Each birth removes a hole and none are restored. By linearity the expected holes after the block are bounded by

$$
 \mathbb E H_{\rm after}\le[1-a r_* /(2D-1)^2]\,\mathbb E H_{\rm before}.
$$

Eventually every angle times $\sqrt D$ is at most $\pi/2$. Thus $r_*\ge4t_{n+D-1}/\pi^2$ by the chord bound on sine. When $p\le1/2$ the series over blocks diverges, so the probability of any hole tends to zero. This gives convergence to the full state.

## Checks

Run **python3 -I -B dilution.py** with NumPy in this directory. The code checks the mean and trace-distance bounds with rational arithmetic and computes the finite table using explicit donor blocks. It compares the constant-angle column to matrix powers of the separately constructed unitary. It also checks the first-order norm loss numerically at half filling in the three-slot examples. The theorem uses the analytic commutator argument. The numerical eigenvalues alone would not establish convergence.

# A speed limit from conserved particle counts

[Code](sectors.py) · [All 32 runs](sectors.csv) · [Interaction moments](rates.py) · [First active singlets](block.md)

**The lowest oscillator must acquire odd counts to look thermal.** For the B upper match the odd probability must reach at least 0.3994. Even at $|\lambda|=1$ its upper bound is about 0.000525 on the simulated interval. Separating particle counts makes the bound stronger because phases common to a count and energy sector have no effect on this readout.

## Pair operator and normalization

On the unit three-sphere write $\Omega=2\pi^2$, $d\mu=dV/\Omega$ and $f_i=\sqrt{\Omega/n_i}\,Y_i$ for real volume-orthonormal harmonics. Index $i$ runs over all $n_i^2$ waves at each positive integer frequency $n_i$. Let $C$ count quanta, $E$ their total free conformal energy and $N_1$ the occupation of the single homogeneous oscillator. The ordered resonant sum is

$$
h=\frac12\sum_{n_i+n_j=n_k+n_l}
 \left(\int f_i f_j f_k f_l\,d\mu\right)a_i^\dagger a_j^\dagger a_k a_l,
\qquad H_{\rm res}=\frac{\lambda}{8\Omega}h .
$$

At fixed pair energy $s$ map an ordered pair $|i,j\rangle$ to $f_i f_j$ by $B_s$. This annihilates the antisymmetric subspace. On normalized symmetric two-body wavefunctions the operator is $B_s^\dagger B_s$. Indeed, each pair of annihilations on $2^{-1/2}\sum u_{ij}a_i^\dagger a_j^\dagger|0\rangle$ yields $\sqrt{2}u_{ij}$, canceling the half in the quadratic form.

Identify $S^3$ with $SU(2)$ and let $\chi_n$ be the character of the representation of dimension $n$. The addition theorem gives $\sum_{i:n_i=n}f_i(x)f_i(y)=\chi_n(xy^{-1})$. Equivalently the character is $\sin(n\theta)/\sin\theta$ at geodesic separation $\theta$. The kernel of $B_s B_s^\dagger$ without a level cutoff is

$$
\sum_{n=1}^{s-1}\chi_n\chi_{s-n}
=\sum_{j=s-1,s-3,\ldots>0}j\chi_j .
$$

The Clebsch–Gordan rule gives one copy of each dimension from $|2n-s|+1$ to $s-1$ in steps of two. Thus exactly $j$ ordered values of $n$ contribute at eligible $j$. By the same addition theorem, $j\chi_j$ is the orthogonal projection kernel onto level $j$ for $d\mu$. The sum is a projection, so every nonzero singular value of $B_s$ is one. **The uncut pair operator is an orthogonal projector.**

Keeping complete levels $n\le M$ compresses this operator. The multiplicity at eligible $j$ becomes $\min(j,2M-s+1)$ for $2\le s\le 2M$ by restricting $s-M\le n\le M$. The corresponding nonzero eigenvalue is the multiplicity divided by $j$. In particular the finite operator is positive and at most the identity. On the symmetric $C$-body space $h$ sums the same operator over unordered pairs, hence

$$
 0\le h\le K_C I,\qquad K_C=C(C-1)/2.
$$

This bound holds for every state, including nonsinglets, and is attained with every quantum at level one. It requires no commutation between different pair terms.

## Which sectors can contribute?

The squeezed product is a rotation singlet. Its exponent pairs creation operators using the real invariant metric within each complete multiplet. Both $E$ and $C$ are even and every oscillator initially has even occupation. The interaction preserves $E,C$ and rotations. The odd-$N_1$ projector $P$ commutes with these same symmetries, so probabilities add across their sectors even for a coherent preparation.

Three families contribute zero at all times.

* The vacuum and all two-particle singlets are stationary within each energy. A singlet pair requires equal levels $n,n$, with one invariant contraction. The normalized trace pair $n^{-1}\sum_{i:n_i=n}|i,i\rangle$ maps to the constant of norm one under $B_{2n}$, since $\sum_{i:n_i=n}f_i^2=n$. Thus its eigenvalue is one even at finite $M$.
* At $E=C$ all quanta have level one.
* At $E=C+2$ a lone level-three excitation with homogeneous spectators cannot be a singlet. The only singlet contains two level-two quanta in the trace pair and $C-2$ homogeneous quanta. Every pair term acts as the identity here. This follows for two equal levels from the trace result and for the symmetric $1,2$ pair because its image $\sqrt{2}f_1 f_i$ with $n_i=2$ has an orthonormal Gram matrix. Thus both this sector and $E=C$ have eigenvalue $K_C$.

Let $w_k$ denote the remaining weight at $C=2k$, keeping $2\le k\le L$. Write $W=\sum w_k$, $\delta$ for an upper bound on the discarded probability, and $t=|\lambda|\Delta\eta/(8\Omega)$. In a count sector the survival amplitude after removing the phase at the middle of the spectral interval has real part at least $\cos(tK_C/2)$ for $tK_C\le\pi$. The initial vector is orthogonal to the odd subspace. Its loss of survival probability bounds odd readout, giving

$$
 p_{\rm odd}(t)\le\delta+
 \sum_{k=2}^L w_k\sin^2\!\left(\min\{\pi/2,t K_{2k}/2\}\right).
$$

The argument also bounds escape from any initially occupied subspace in a count sector. For the reference B preparation, excluding the stationary sectors gives an all-time ceiling of 0.54523, above the target 0.34222. These exclusions alone leave open eventual agreement for all eight cases.

## Remove unobservable phases before taking the variance

Let $\psi_k$ be the unnormalized remaining vector at $C=2k$. In this paragraph brackets with subscript $k$ mean $\langle\psi_k|\cdot|\psi_k\rangle$, so $\langle1\rangle_k=w_k$. Define

$$
 \bar E_k=\langle E\rangle_k/w_k,\qquad
 V_k=\langle E^2\rangle_k-w_k\bar E_k^2,\qquad
 D_k=\langle Eh\rangle_k-\bar E_k\langle h\rangle_k.
$$

Subtract from $h$ the operator $F$ given on each retained count by

$$
 F_k=\langle h\rangle_k/w_k+(D_k/V_k)(E-\bar E_k).
$$

Use zero slope if $V_k=0$. As $F$ commutes with $h,P$, the replacement $h\to h-F$ leaves odd probabilities unchanged. Subtracting $F_k\psi_k$ projects $h\psi_k$ orthogonally off the span of $\psi_k$ and $(E-\bar E_k)\psi_k$. These two directions are orthogonal and both have even $N_1$. The mean of $h-F$ vanishes on the remaining vector. Let $f_k$ denote the stationary probability at retained count $2k$ and $p_1$ the probability of exactly one pair over all energies. The unnormalized remaining variance is at most

$$
 R=\langle h^2\rangle_{\rm full}-p_1-
 \sum_{k=2}^L\left(K_{2k}^2 f_k+
 \frac{\langle h\rangle_k^2}{w_k}+\frac{D_k^2}{V_k}\right).
$$

The full second moment includes the nonnegative contribution from $k>L$. For the normalized remaining state the speed in projective Hilbert space is therefore at most $\sqrt{R/W}$, since the velocity orthogonal to a Schrödinger state has norm equal to the generator's standard deviation. The angle to the initial ray is at most the integrated speed. Odd probability is bounded by the sine squared of this angle. Restoring the weights gives a second, independent bound

$$
 p_{\rm odd}(t)\le\delta+W\sin^2\!\left(\min\{\pi/2,t\sqrt{R/W}\}\right).
$$

For the unprojected geometric law at the same mean free energy, $p_*=1/(1+e^\beta)$ with $\sum_{n\le M} n^3/(e^{\beta n}-1)=\langle E\rangle$. Total variation at most 0.01 requires $p_{\rm odd}\ge p_*-0.01$. Thus for the cases here

$$
 |\lambda|\Delta\eta\ \ge\
 8\Omega\sqrt{W/R}\,\arcsin\sqrt{(p_*-0.01-\delta)/W}.
$$

## Numerical comparison

The reference calculation uses 320 radial cells and 512 levels. The width and variance columns give the two lower bounds on $|\lambda|\Delta\eta$. The last column divides the variance result by the [release duration in conformal time](clock.csv). Entries are approximate.

| Input | Thermal odd | Width | Variance | Required $\lvert\lambda\rvert$ |
|---|---:|---:|---:|---:|
| B reference | 0.34222 | 26.638 | 54.286 | 431.70 |
| B lower | 0.41418 | 0.158 | 0.696 | 35.05 |
| B middle | 0.41709 | 0.200 | 0.803 | 30.25 |
| B upper | 0.40942 | 0.308 | 1.255 | 29.86 |
| A reference | 0.34223 | 26.628 | 54.315 | 419.02 |
| A lower | 0.41359 | 0.161 | 0.710 | 39.58 |
| A middle | 0.41623 | 0.205 | 0.814 | 40.13 |
| A upper | 0.40872 | 0.308 | 1.264 | 32.10 |

Across all 32 runs the variance bound requires $|\lambda|>29.85$. Reaching this strength would give no guarantee of thermalization. These are conditional tests of the resonant model over a fixed simulated interval. Extrapolating a weak-coupling treatment to the inferred couplings requires separate justification.

## Computing all count moments

Use $q_n=|z_n|^2$, $a_n=n^2/2$ and the [count generating function](../HDBLAST_ACTIVATION_20261228/counts.md)

$$
 G(x)=\prod_n\left(\frac{1-q_n}{1-xq_n}\right)^{a_n},
 \qquad p_k=[x^k]G(x).
$$

For $g_k=(1/2)_k q_1^k/k!$ the stationary weights at retained counts are $f_k=G(0)(g_k+2q_2 g_{k-1})$. The two terms have energies $2k$ and $2k+2$, respectively. Subtract their contributions to each moment using $h=K_{2k}$.

Before that subtraction put $X_n=xq_n/(1-xq_n)$ and $\mathcal D=x\,d/dx$. Set $A=\sum nX_n$, $b=\sum a_nX_n$, $T=\sum n^3 X_n$, $U=\sum n^4 X_n$. The recursion is $\mathcal D G=bG$. Weighting by $x^{C/2}$ before normalization simply rescales the squeezed amplitudes by $\sqrt{x}$ in the state vector. Since $h$ conserves $C$, its tilted mean follows from the same Wick contractions as [the full moments](rates.py), with $H=A^2+\mathcal D b$. The series for $E,E^2,h,Eh$ are respectively

$$
 GT,\quad G(T^2+2\mathcal D U),\quad GH,\quad
 G(TH+8A\mathcal D b+\mathcal D^2 T).
$$

For the mixed moment one may tilt $q_n$ further by $e^{2nu}$ and differentiate $GH$ at $u=0$. The coefficient of each series gives the unnormalized moment at that count. The total second moment $\langle h^2\rangle_{\rm full}$ comes from the full variance plus the squared mean in [rates.py](rates.py).

Run **python3 -IB sectors.py** to verify the saved table with Python, NumPy and SciPy. The code checks character multiplicities through $s=64$, both count and energy means, energy variance, the mean interaction and both charge covariances against full-state calculations. It also checks that the residual dominates the direct initial transition norm squared. As a separate count-by-count test, the [Cartesian harmonic vertices](fock.py) contract explicit even Fock vectors for $z=(0.25+0.1i,0.2i,-0.12)$. This compares all five series $1,E,E^2,h,Eh$ at $C=2,4,6,8$ with absolute tolerance $10^{-13}$ and relative tolerance $10^{-12}$. With $(L,r)=(64,3)$ at reference and $(512,1.1)$ otherwise, the tail obeys $\delta=G(r)r^{-(L+1)}<10^{-18}$ on these inputs. This analytic bound concerns the count truncation. Floating-point evaluations and the physical approximations of the simulated histories have separate uncertainties.

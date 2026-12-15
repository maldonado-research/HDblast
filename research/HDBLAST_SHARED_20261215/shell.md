# Can a growing number of channels overcome weaker individual couplings?

[Study guide](README.md) · [Shell calculation](shell.py) · [Independent quantum check](paircheck.py)

**Single-channel strengths and the number of channels do not determine the yield.** In a matched-pair model with 1,048,576 final channels, one sequence produces at most 11 pairs on average. Another produces more than 5,037. Both use the same donor budget and the same coupling magnitude to every channel at every encounter. Only signs change. Both transfer a small fraction of the available energy at the stated angle.

This is a separate test of the [weakening-source assumption](exposure.md). The earlier model has one common boson mode. Here each fermion has its own boson partner. The calculations below illustrate how phase space and coherence can enter a production law. The channel count and encounter schedule are inputs.

## A shell of matched pairs

Give each label $j$ an orthogonal boson mode $b_j$ and fermion mode $c_j$. They can represent opposite momenta on a degenerate shell. A fresh donor fermion $a_n$ has energy 0.5 and each daughter energy 0.25. Assume independent donor occupations with common probability $f>0$, zero initial daughters, exact resonance and no scattering between contacts. Let the interaction-picture rotation at step $n$ be

$$
 U_n=\exp\left[-i\left(a_n\sum_j g_{nj} b_j^\dagger c_j^\dagger+\mathrm{h.c.}\right)\right].
$$

The complex areas $g_{nj}$ include duration and phases. The donor labels are distinct, for example orthogonal input packets in a model with engineered interactions. Momentum conservation is compatible with opposite momenta and zero total donor momentum. No derivation of the independent donor supply, form factors or phases is assumed.

The differences $n_{b_j}-n_{c_j}$ are conserved separately. From empty, only $|0,0\rangle$ and $|1,1\rangle$ occur at each label. The composite creation operator $P_j^\dagger=b_j^\dagger c_j^\dagger$ has unit matrix element between these states and vanishes on the second. The fermion supplies the signs between different labels. On this invariant space the composites and donors obey the canonical fermionic anticommutation relations. The conversion is a passive fermion rotation, with energy conserved in both directions. These strict matching conditions prevent independent boson accumulation in a single channel. They would fail if the partners scattered separately.

## What a population-only treatment misses

Pad all vectors and matrices to the final number of labels with initially empty, uncoupled modes. Set $\theta_n=\|g_n\|_2$, $u_n=g_n/\theta_n$ as a column, $r_n=\sin^2\theta_n$ and

$$
 A_n=I-(1-\cos\theta_n)u_nu_n^\dagger,\quad
 B_n=A_n\cdots A_1,\qquad C_{ij}=\langle P_j^\dagger P_i\rangle .
$$

A zero pulse means $A_n=I$. Only the direction $u_n$ exchanges with the fresh donor. Resolving the two-mode rotation gives

$$
 C_n=A_n C_{n-1} A_n^\dagger+f r_n u_nu_n^\dagger
     =f(I-B_nB_n^\dagger),\qquad
 \Delta\mu_n=r_n(f-u_n^\dagger C_{n-1}u_n),
$$

where $\mu_n=\mathrm{Tr}\,C_n$ is the mean pair count. The second equality follows by induction using $I-A_n A_n^\dagger=r_nu_nu_n^\dagger$. The selected occupation $u_n^\dagger C_{n-1}u_n$ includes off-diagonal correlations and accounts for inverse transfer. Since $0\le C_n\le fI$, the mean is nondecreasing for the assumed inputs.

For example, two labels and a full first pulse into $(1,1)/\sqrt2$ give both ordinary fermion occupations $f/2$. Using that same direction again gives zero net growth. A second full pulse into $(1,-1)/\sqrt2$ gives growth $f$. Every squared coupling magnitude is identical between the alternatives. The second pulse sees a different occupation of its selected combination. The ordinary single-fermion covariance is diagonal because moving a lone fermion leaves the matched space. The missing information is in the **pair** covariance.

The joint input is a product of independent fermion occupations in the effective variables. All transformations are linear on these variables. Hence their normally ordered correlation functions retain the determinant rule by multilinearity of the initial fermionic contractions, and the same holds on restriction to the outgoing modes. For a subset $S$ the probability of finding every label in $S$ occupied is $\det C_{S,S}$. Expanding the count generating function over subsets gives

$$
 \mathbb E z^m=\det[I+(z-1)C].
$$

Equivalently the count is a sum of independent Bernoulli variables with parameters equal to the eigenvalues of $C$. This independence refers to the diagonal basis of the composite covariance. It need not hold for measured individual labels.

## A resource bound for any directions

Let $d$ be the dimension spanned by the nonzero coupling vectors, $Q=\prod_n\cos^2\theta_n$. For $d>0$,

$$
 1-Q\ \le\ \mu_N/f\ \le\ d(1-Q^{1/d})\ \le\ d.
$$

On this span $B_NB_N^\dagger$ has eigenvalues $\lambda_i\in[0,1]$ with product $Q$ by the determinant of each rank-one update. Apply $1-\prod_i\lambda_i\le\sum_i(1-\lambda_i)$ and the arithmetic-geometric mean inequality. A common direction attains the first endpoint. Full passes over an orthonormal basis with equal angles attain the second. If all couplings vanish the mean is zero. The bound separates the available single-mode transfer from the number of directions actually explored.

## Aligned phases on nested shells

At each step let $K_n$ be the nondecreasing number of active labels and $u_n$ the flat positive vector on the first $K_n$. New entries have zero occupation. Define the selected vacancy before a pulse by $z_n=K_n(1-u_n^\dagger C_{n-1}u_n/f)$, with $K_0=0$. Immediately after a pulse this vacancy is multiplied by $1-r_n$. Adding slots gives

$$
 z_1=K_1,\qquad z_n=K_n-K_{n-1}+(1-r_{n-1})z_{n-1},\qquad
 \Delta\mu_n/f=r_n z_n/K_n .
$$

Each added amount $K_i-K_{i-1}$ contributes to transfers at later times with weights $r_n\prod_{j=i}^{n-1}(1-r_j)$ summing to at most one. Since $K_n\ge K_i$ for $n\ge i$,

$$
 \mu_N/f\le\sum_i\frac{K_i-K_{i-1}}{K_i}\le 1+\log(K_N/K_1).
$$

This holds for any angles and any number of repetitions. With $B$ successive doublings from one slot the sharper first sum is $1+B/2$.

## Equal budgets, different signs

At epoch $b=0,\ldots,B$ take $K=2^b$ slots and $K$ fresh donors. Every pulse has magnitude $\theta/\sqrt K$ per active label. Thus an individual coupling shrinks, while the norm $\theta$ and collective transfer probability $r=\sin^2\theta$ stay fixed. The number of donors through epoch $B$ is $2^{B+1}-1$.

* **Aligned.** Repeat the same flat positive vector. The doubling bound applies.
* **Orthogonal sweep.** Use each row of a normalized Walsh–Hadamard matrix once. All entries are $\pm1/\sqrt K$. Over the epoch the product of the $A$ matrices is $\cos\theta\,I$. Thus the normalized mean $y_b=\mu/f$ satisfies $y_b=(1-r)y_{b-1}+r2^b$, $y_{-1}=0$. Its fraction per slot is
$$
 y_B/2^B=\frac{2r}{1+r}\left[1-\left(\frac{1-r}{2}\right)^{B+1}\right].
$$
* **Random signs.** Draw independent fair signs each time. Conditional on the past, $\mathbb E[u u^\dagger]=I/K$. Thus the normalized mean in expectation updates by $y\mapsto(1-r/K)y+r$ at each encounter. During one epoch the deficit from $K$ is multiplied by $(1-r/K)^K$. The expectation is over the signs as well as the particle counts.

For $\theta=\pi/64$ and $f=1$, the mean counts are

| Final slots | Donors used | Aligned | Orthogonal sweep | Random sign average |
|---:|---:|---:|---:|---:|
| 1,024 | 2,047 | 1.9742 | 4.9167 | 4.9108 |
| 32,768 | 65,535 | 4.4980 | 157.4056 | 157.2167 |
| 1,048,576 | 2,097,151 | 6.9980 | 5,037.0504 | 5,031.0061 |

The last swept case transfers about 0.2402% of the original donor energy. The aligned fraction per slot tends to zero. The swept fraction tends to about 0.48037% of one pair per slot. The limit is a mean density, with no assertion of a common temperature. The same comparison at $\theta=\pi/4$ gives a limiting swept fraction of $2/3$. There is no inference here that a physical source can realize these sign patterns.

## Does a typical random sequence resemble its average?

Yes for the **fraction per slot** in this doubling experiment. Condition on the signs through step $n$ and set $Y_n=\mu_n/f$, with $\mu_n$ the expectation over quantum readouts at these signs. Let $a_n=1-r_n/K_n$. The deviation $\xi_n=Y_n-\mathbb E[Y_n\mid\text{past}]$ is conditionally centered in an interval of width at most $r_n$ by the selected occupation formula. The conditional recurrence gives

$$
 Y_N-\mathbb E Y_N=\sum_{n=1}^N \xi_n\prod_{h=n+1}^N a_h .
$$

For a deterministic schedule, $r_n^2\le K_N(1-a_n^2)$. Thus the sum of squared interval widths after weighting by the products is at most $K_N$, by telescoping. Applying Hoeffding's exponential bound conditionally at each step gives

$$
 \Pr(|Y_N-\mathbb E Y_N|\ge\epsilon K_N)\le2e^{-2\epsilon^2 K_N}.
$$

At the doubling endpoints these probabilities are summable. For fixed $r$, the expected normalized fraction per slot converges to $(1-e^{-r})/(1-e^{-r}/2)$, since its successive affine updates have slopes at most $1/2$ and limiting multiplier $(1-r/K)^K\to e^{-r}$ on the deficit. The random normalized mean fraction has the same limit almost surely. Given any signs the actual count is a sum of $K_N$ independent Bernoulli variables in the covariance eigenbasis, so its fraction concentrates around $\mu_N/K_N$ by the same bounded-variable inequality. These statements control fractions in large shells. They do not imply small relative errors at low counts.

## Reproduction and scope

[Matrix checks](shell.py) reproduce the table, enclose the last swept count above 5,037 using rational bounds on sine, compare small shells with direct covariance propagation and enumerate all sign choices through eight slots. The large-shell rows use the exact scalar reductions. The [independent number-state calculation](paircheck.py) constructs a 432-dimensional three-label system including second boson levels, verifies invariance of the 16-dimensional donor-plus-pair sector, then checks 296 pulse readouts. It tests complex phases, occupation moments, the count law and the distinction between ordinary and composite correlations.

These are applications of standard fermionic rotation and determinant methods, related to the [fermionic walk literature](returntest.md). No priority claim is made. Exact pair matching, programmable phases, no separate scattering of either partner, equal energies and the imposed growth schedule are substantial restrictions. The next question is which overlaps $u_n^\dagger u_j$ follow from a specified source in a growing volume, and how violations of matching alter the result.

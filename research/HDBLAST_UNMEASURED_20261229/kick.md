# A sudden quartic can change parity while extracting energy

[Study](README.md) · [Matched controls](kick_match.csv) · [Work](kick.csv) · [Vacuum costs](kick_uv.csv) · [Calculation](kick.py)

An odd count in the first mode need not mean that the interaction heated the field. At delay $s=0.15$ after a release of duration $0.15$, apply the **same** ideal impulse of area $\theta=0.005$ to the offset pulse and the switch-only preparation. Both lose mean free energy through cutoff $M=5$. Both gain it at $M=6,7,8$. In every case the pulse gives a higher probability of odd counts. The reversal in work and the probability separation hold on all four input grids tested, conditional on their numerical states.

| Highest level $M$ | Pulse work | Control work | Pulse odd probability, % | Control odd probability, % |
|---:|---:|---:|---:|---:|
| 3 | −0.55556 | −0.35532 | 0.1333–0.1364 | 0.0783–0.0799 |
| 4 | −0.47097 | −0.29085 | 0.3034–0.3140 | 0.1909–0.1964 |
| 5 | −0.25933 | −0.11536 | 0.5380–0.5628 | 0.3604–0.3733 |
| 6 | +0.20718 | +0.29257 | 0.8330–0.8811 | 0.5841–0.6092 |
| 7 | +1.1457 | +1.1415 | 1.2145–1.3035 | 0.8823–0.9296 |
| 8 | +2.8894 | +2.7553 | 1.6825–1.8405 | 1.2576–1.3428 |

Full grid. Probability intervals use moment inequalities, rounded outward on the calculated values. Uncertainty in the input states is omitted. These are exploratory choices of delay and area. The [matched table](kick_match.csv) also includes areas 0.001 and 0.015. At 0.015 the bounds on the full grid overlap for $M\ge5$, leaving the sign of the contrast unresolved by that test. All work is in conformal units.

## A statement valid at every area

Use the [local vertex](../HDBLAST_BLOCKS_20261229/local.md) at one instant. Retain all $n^2$ real harmonics of frequency $n$ for $1\le n\le M$, with unit norm under angular **average** on the three-sphere. Initially use the [released state](../HDBLAST_PROBE_20261229/README.md) of levels 1–3 entangled with the pump, appending independent free vacua in 4 through $M$. This extension leaves the launch dynamics fixed. A launch with all levels interacting would require a new calculation. There is no initial energy or number measurement.

Write $\int_x$ for angular average and $\phi_x=\sum_{n,a}Y_{na}(x)q_{na}$. In the free vacuum the variance is $v=\sum_{n=1}^M n/2$. Let

$$
 V=\int_x(\phi_x^4-6v\phi_x^2+3v^2),\qquad U=\exp(-i\theta V).
$$

For the canonical oscillators $U^\dagger p U=p-\theta\nabla V$. Normal ordering removes the free vacuum constant from the free Hamiltonian $H_0$. With expectations evaluated after a free delay $s$, the exact change is

$$
 W_M=\langle U^\dagger H_0 U-H_0\rangle_s
 =-\theta\,\partial_s\langle V\rangle_s+\theta^2 C_M,\qquad
 C_M=\tfrac12\langle|\nabla V|^2\rangle_s .
$$

The derivative follows from the symmetrized product of momentum with the gradient. There is no occupation cutoff in the impulse. The finite launch vector is embedded in the full oscillator spaces of the retained modes. The derivative can have either sign. For example, on the full offset pulse the coefficient of $\theta$ is $+73.16$ immediately after release and $-119.69$ at $s=0.15$. It vanishes for an initially free-energy-diagonal ensemble. An externally prescribed pulse of profile $\theta f(s)$ has a first-order work coefficient given by integrating that same linear coefficient against $f$. The sudden quadratic formula does not follow for such a pulse.

For first-level coordinate $q=q_{11}$ let $g_x=\phi_x-q$ and $X=4q\int_x g_x^3$. Since $\int_x g_x=0$, the odd part of $V$ under $q\mapsto-q$ is exactly $X$. The even and odd parts commute. Starting from even parity, projection after the impulse gives

$$
 P_{\rm odd}=\langle\sin^2(\theta X)\rangle_s,\qquad
 \max(0,\theta^2 A-\theta^4 D/3)\le P_{\rm odd}\le\min(1,\theta^2 A),
 \quad A=\langle X^2\rangle_s,\quad D=\langle X^4\rangle_s .
$$

The bounds follow from the global quadratic and quartic cosine inequalities. For $M\ge3$, $X$ is a nonconstant polynomial. At nonzero area its sine vanishes on a countable union of polynomial zero sets of Lebesgue measure zero. Thus every normalizable even input gives strictly positive odd probability. This includes vacuum. The spectral measure of $X$ also has an integrable density by the coarea formula away from its null critical set, giving $P_{\rm odd}\to1/2$ as $|\theta|\to\infty$ at fixed $M$. Such areas require unbounded energy. Parity is an ideal mode statistic here. The [whole-field parity constraint](speed.md) survives this local change of first-mode parity. A feasible readout, a physical switch and thermalization remain separate questions.

## What survives a fixed energy budget?

Let $\chi_n(\gamma)=\sin(n\gamma)/\sin\gamma$ for separation $\gamma$ and $m_{ijkl}=\int_y\chi_i\chi_j\chi_k\chi_l$ at fixed $x$. By angular momentum addition this integer is the size of the intersection of the two lists $|i-j|+1,|i-j|+3,\ldots,i+j-1$ and $|k-l|+1,\ldots,k+l-1$ in steps of two. For high levels initially in vacuum the final free energy satisfies

$$
 \langle H_0\rangle_{\rm after}\ \ge\ \theta^2 L_M,\qquad
 L_M=6\sum_{i,j,k,l=4}^M l\,m_{ijkl}.
$$

Indeed the final free energy of levels $l>3$ is exactly the sum of $\theta^2\|\partial_{la} V\,|\Psi\rangle\|^2/2$ over their coordinates. This follows by translating their annihilators, which annihilate the initial state. Keep only the projection of each derivative onto **three high quanta**. Normal ordering then selects just the pure high cubic. The three vacuum contractions across its two copies give $3!$, the derivative has a factor 4, and the three two-point kernels are $\chi_n/2$. Summing the differentiated harmonics supplies $l\chi_l$. All dropped norm squares and the final free energy of the low levels are nonnegative.

At $\theta=0.15$, $M=8$ this floor alone is 1124.415, exceeding the entire [auxiliary wall budget](../HDBLAST_PROBE_20261229/clock.md) on these grids. For fixed bounded budget, $L_M$ grows as $\Theta(M^6)$, so $|\theta|=O(M^{-3})$. The upper estimate uses $m\le M$. For a lower estimate restrict all four labels to even integers in $[3M/4,M]$, for which both lists share order $M$ terms. The expression for $A$ below has at most order $M^3$ terms with uniformly bounded coefficients and fixed low moments. Thus **every affordable sequence of these impulses has $P_{\rm odd}=O(M^{-3})$** for the stated preparations. The bound holds uniformly in free delay, since the low moments are finite trigonometric polynomials. A [smooth finite-duration interaction](uv.md) requires a different ultraviolet analysis.

The CSV field **credit** is $B-K-\langle H_0\rangle_s$ from the earlier clock and release tables. **edgeM** is the positive solution of $W_M=\mathrm{credit}$, assuming the pump is unchanged and all remaining clock energy may be spent. **CM** gives $C_M$, **WM** gives $W_M$ at area 0.15. This is an endpoint test. A drive scaled to arbitrarily short duration can require arbitrarily large intermediate interaction energy, even when the endpoint work is negative. No physical clock implementing the impulse is assumed. The earlier conditional time limit allows the illustrative delays in the radiation continuation. It gives no reason to assume that a finite pulse has the sudden response.

## Reconstructing the moments

The preparation has independent orthogonal symmetry in each level, including any radial correlations between them. Given $R_n=\sum_a q_{na}^2$, the directions are independent and uniform. The addition kernel is $\sum_a Y_{na}(x)Y_{na}(y)=n\chi_n$. Formally compute Gaussian pairings with covariance $\sum_n(R_n/n)\chi_n$. Then apply a linear functional $\mathcal E$ to the resulting polynomials. First replace $R_n=n/2$ above level 3. For each remaining monomial use

$$
 \mathcal E\!\left[\prod_{n=1}^3 R_n^{j_n}\right]
 =\left\langle\prod_{n=1}^3 R_n^{j_n}\right\rangle_s
 \prod_{n=1}^3\frac{(n^2)^{j_n}}{\prod_{a=0}^{j_n-1}(n^2+2a)} .
$$

This divides out the Gaussian radial moments to obtain the conditional angular averages. It makes no Gaussian approximation to the released state. With $S=\sum R_n$, $T=\sum_n(R_n/n)\chi_n$ and $K_M=\sum_n n\chi_n$,

$$
 \langle V\rangle_s=3\mathcal E[(S-v)^2],\qquad
 C_M=8\mathcal E\left[9(S-v)^2 S+6\int_y K_M T^3\right].
$$

The two terms are the one-cross-pair and three-cross-pair contributions from the two normal-ordered cubics. Since $S-v=R_1+R_2+R_3-3$ after substitution, the linear work is independent of the appended modes. Substituting pure vacuum for every level gives $C_M=6\sum_{i,j,k,l=1}^M l\,m_{ijkl}$.

For parity, put $t_n=R_n/n$ for $2\le n\le M$ and zero otherwise. Define $b_n=\sum_{ij}m_{1ijn}t_i t_j$, $J=\sum_n b_n t_n$, $F=\sum_n (b_n t_n/n)^2$. Then

$$
 A=16\mathcal E[6 R_1 J],\qquad
 D=256\mathcal E[3 R_1^2(108J^2+1944F+1296Z)].
$$

Here $Z$ sums $\prod_{r=1}^6 t_{n_r}$ times the squared Wigner $6j$ symbol with top row spins $(n_r-1)/2$ for $r=1,2,3$ and bottom row for $r=4,5,6$. To see this, expand four integrated cubics by Wick pairing. A self-contraction leaves one leg whose angular average vanishes. The remaining graphs have equal multiplicities on opposite edges, partitioning 3. Three disconnected pairings each give $36J^2$. Six doubled-edge cycles each give $324F$ by character convolution. The complete tetrahedron has $6^4$ contractions. Identify the unit three-sphere with $SU(2)$ and write $\chi_n(x^{-1}y)$ as a trace of representation matrices. Haar integration at each trivalent vertex projects onto the unique normalized singlet, or zero if forbidden. Contraction of the four singlets on one set of indices gives the tetrahedral $6j$ up to sign. The other indices give its conjugate. [kick_parity.py](kick_parity.py) uses the factorial Racah sum, with the convention of [DLMF §34.4](https://dlmf.nist.gov/34.4).

As an independent check at $M=3$, let $B$ be the vector of second-level coordinates and $C$ the traceless symmetric matrix of third-level coordinates in the earlier normalized tensor basis. Sphere moments give $\int_x g_x^3=\sqrt3(2B^T C B+\mathrm{tr}\,C^3)$. Rotate $B$ onto the first axis and average over the nine-dimensional direction of $C$. The code performs this polynomial average with independent Gaussian variables and divides by their radial moments. Every second- and fourth-moment coefficient agrees exactly with the graph computation. The simpler result is $A=\langle16R_1R_2^2R_3+(288/143)R_1R_3^3\rangle_s$.

## Reproduction and checks

Run **python3 -IB kick.py** with the [Fourier table](kick_moments.csv) and the sibling **HDBLAST_PROBE_20261229** study. The standard-library check tests character multiplicities by angular quadrature, $6j$ orthogonality, vacuum creator norms, the independent tensor calculation, first moments against all corresponding earlier covariances, and the CSV outputs. The fields **odd2** and **odd4** in [kick.csv](kick.csv) are $A,D$ at $M=3$. The optional **theta_star** maximizes the displayed lower polynomial for each state separately, with bounds **odd_lo**, **odd_hi** and **work_star** at that area. The matched test instead fixes one common area.

To regenerate the inputs from the [launch script](launch.py) cache, run **python3 -IB kick_source.py CACHE** with NumPy and SciPy installed. [kick_source.py](kick_source.py) computes moments of $R_1^iR_2^jR_3^k$ in the earlier pair bases at 45 equally spaced delays over one period $\pi$. Reconstruct each with $c_0+2\mathrm{Re}\sum_{h>0}c_h e^{2ihs}$, $h\le i+2j+3k\le20$. Padding each radial basis by three pair sites suffices for projected powers up to six, since the squared coordinate is tridiagonal and a path returning to the retained space can travel at most three sites outside. Checks compare with direct powers formed from coordinate, momentum and dilation matrices and with two delays outside the Fourier grid. The matching tolerances test numerical reproducibility. They are not bounds on the underlying launch discretization, particularly its high moments.

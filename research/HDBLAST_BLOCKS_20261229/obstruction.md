# What survives arbitrary resonant exchange?

[Study](README.md) · [Initial populations](weights.csv) · [Bounds](obstruction.csv) · [Exact arithmetic](obstruction.py)

**The four oscillators at frequency two retain a measurable signature of pair production.** This holds at every time in the isolated exchange model, even after unknown phases or durations are averaged. The argument uses two conservation laws and rotation symmetry. A second test on the full field survives arbitrary unitary mixing within sectors.

Here $N=t_1+t_2+t_3$ and $E=t_1+2t_2+3t_3$ count particles and free conformal energy. Conservation means that each joint sector keeps its weight $p_{N,E}$, a stronger condition than fixed means. Initially each level is a radial singlet with even occupation, allowing superpositions, correlations and mixing after the pump is traced out. All bounds use trace distance $T(\rho,\sigma)=\tfrac12\|\rho-\sigma\|_1$, which is at least the difference of the two probabilities of any measurement outcome.

| Full grid, lower bounds rounded down | Centered | Offset | Ground control |
|---|---:|---:|---:|
| Level two vs thermal mixtures | 0.11290 | 0.06830 | 0.09305 |
| Level two vs arbitrary coherent-state mixtures | 0.10272 | 0.06214 | 0.08466 |
| Full field vs uniform mixtures within $(N,E)$ sectors | 0.46407 | 0.61634 | 0.56288 |
| Full field vs uniform mixtures within their $O(4)$ singlets | 0.14804 | 0.32179 | 0.24110 |
| Two-particle inversion vs singlet thermal mixtures | 0.01727 | 0.00661 | 0.01639 |

The comparisons have different assumptions. These numbers cannot be added. All three preparations, including the control released without a pulse, violate the tested equilibrium conditions.

## A test on level two alone

Assume the dynamics retains physical $O(4)$ singlet support and the sector weights. Write $b_i$ for the four level-two annihilators. Since $E-N=t_2+2t_3$ is even, $t_2$ stays even. If $E=N+2$, then $(t_2,t_3)$ must be $(2,0)$ or $(0,1)$. One level-three quantum is a traceless symmetric tensor with no singlet. The unique allowed level-two state is therefore

$$
 |s\rangle=\frac{\sum_{i=1}^4 (b_i^\dagger)^2}{\sqrt8}|0\rangle.
$$

Hence $p_s\ge w=\sum_{N\le60}p_{N,N+2}$ in the reduced state, since the measurement commutes with $N,E$ and other sectors contribute nonnegative probabilities. This argument permits any noise that respects the stated support and weights.

For a comparison class satisfying $p_s\le C p_{\rm odd}$, the effect $(|s\rangle\langle s|+C P_{\rm even})/(1+C)$ gives

$$
 T\ \ge\ \frac{w}{1+C}.
$$

* In a free Gibbs component let each $b_i$ have geometric ratio $q$ with $0\le q<1$. Then $p_s=q^2(1-q)^4$ and $p_{\rm odd}=4q(1+q^2)/(1+q)^4$. The ratio for $q>0$ is bounded by $q(1-q^2)^4/4$, maximized at $q=1/3$. Thus $C=1024/19683$ works for any probability mixture, including fluctuations in temperature and chemical potential.
* In a coherent state with amplitudes $z_i$ and $\lambda=\sum|z_i|^2$, $p_s=e^{-\lambda}|\sum z_i^2|^2/8$ and $p_{\rm odd}=e^{-\lambda}\sinh\lambda$. The ratio for $\lambda>0$ is at most $\lambda/[8(1+\lambda^2/6)]\le\sqrt6/16<5/32$. Use $C=5/32$ for arbitrary positive mixtures.

The zero-intensity cases satisfy the inequalities directly. These tests require resolving the radial pair or an equivalent observable in the four harmonics. A point detector need not access it. Conditioning an equilibrium ensemble on exact global charges can change these marginal laws.

## Full-field support under unitary evolution

A field-only unitary preserving $N,E$ preserves the rank of each diagonal block. The initial rank is at most $r$, the number of all-even triples in the block, since each such triple carries only one radial ray. Denote the evolved support projector there by $P$. Compare with any mixture uniform in each sector of dimension $D$, allowing arbitrary weights. This includes the free Gibbs family and its mixtures. One may instead take $D$ to count only the physical singlets and compare with the corresponding restricted equilibrium family.

Set $b=r/D$ in each retained block. Use the effect $\min(1,a/b)P$ for $0\le a\le1$, and $aI$ elsewhere. Its expectation in every comparison state is at most $a$, since the overlap with $P$ has trace at most $r$. Thus

$$
 T\ge\max_{0\le a\le1}
 \sum_{\text{retained }(N,E)}p_{N,E}\big[\min(1,a/b)-a\big].
$$

The maximum occurs at a breakpoint $a=b$ or an endpoint. The table records the optimizing $a$. If the target must also match all sector weights, taking $P$ in retained sectors and zero elsewhere gives the stronger fixed-weight bound $\sum p_{N,E}(1-b)$. Both results survive dephasing between sectors or independent level phases applied before evolution. Averaging different unitaries **within** a block may increase its rank, so the rank bounds do not generally survive that average.

For $x=E-N$, sum over $\max(0,x-N)\le j=t_3\le\lfloor x/2\rfloor$ with $i=t_2=x-2j$. In the retained sectors $N,x$ are even and $r$ counts the even $j$. Each term contributes $\binom{i+3}{3}\binom{j+8}{8}$ states. For $x>0$, every even $j\ge2$ contributes at least 45. If $j=0$ is allowed, $j=0,1$ contribute at least $10+9$. Thus $D\ge19r$ on this part of the full field. Taking $a=1/19$ suffices for the full-sector bounds shown above.

For the singlet count replace each binomial product by the coefficient of $u^iv^j$ in

$$
 \prod_{k=2}^4\frac1{1-v^k}
 \prod_{k=0}^3\frac1{1-u^2v^k}.
$$

Here $u,v$ track degrees of the creator vector $B$ and traceless symmetric creator matrix $M$. Orthogonal contractions form cycles $\mathrm{tr}(M^k)$ and chains $B^TM^k B$. Cayley–Hamilton reduces them to the indicated powers. These seven polynomials are independent. For generic diagonal $M$, the three traces determine its eigenvalues up to order and a Vandermonde matrix recovers the four squared vector entries from the chains. Even a lower count from these independent states suffices for the inequality.

The code cross-checks all $i+j\le60$ with even $i$ by $SU(2)\times SU(2)$ weights. The tensor has spins $(1,1)$. Two finite differences of its symmetric-power weight counts extract irreducible multiplicities. The vector's symmetric power contains $(k,k)$ once each for $k=0,\ldots,i/2$ by harmonic decomposition. Summing matching multiplicities gives the $SO(4)$ dimension. This includes the reflection-odd sector, generated by $\det[B,MB,M^2B,M^3B]$ times the even invariants. Indeed one antisymmetric tensor needs four independent chains, and pairs of antisymmetric tensors reduce to ordinary contractions. The extra count is therefore the coefficient shifted by degrees $(4,6)$.

## A population test that survives block mixing

At $N=2$ the singlet spaces at $E=2,4,6$ each have dimension one. For a free Gibbs ensemble restricted to physical singlets at nonnegative inverse temperature, their populations are nonincreasing with $E$. This survives arbitrary mixtures and conditioning on $N$ or energy parity. The supplied preparations have **both** higher populations larger than $p_{2,2}$. An effect equal to one on $(2,4),(2,6)$, zero on $(2,2)$ and $2/3$ elsewhere gives the floor

$$
 T\ge(p_{2,4}+p_{2,6}-2p_{2,2})/3.
$$

The measurement here uses only conserved sector weights. It does not exclude arbitrary reweighting by energy. For a further check against unconditioned coherent-state mixtures, the table's excited-even bound is half the retained nonvacuum weight. Use the effect accepting positive even $N$ and accepting the vacuum with probability $1/2$. On coherent states its mean is $(1+e^{-2\lambda}-e^{-\lambda})/2\le1/2$ for total intensity $\lambda$.

## Scope and reproduction

Run **python3 obstruction.py** from this directory. It uses the standard library and the supplied decimal probabilities as exact rationals. It sums all initial triples through $N=60$ without renormalization. Omitted blocks contribute zero to the reported lower bounds. Each bound is rounded down after computation. Projection error, preparation error and additional physical levels remain outside the arithmetic guarantee.

These obstructions concern free equilibrium under specified conservation laws. They allow relaxation of other observables, equilibration after coarse graining and ensembles conditioned on further charges. A bath, number-changing reactions, other levels or a changed Hamiltonian require fresh tests. No timescale or cosmological detection follows from a trace distance.

# Following exchange through the angular states

[Study](README.md) · [Hamiltonian](../HDBLAST_PROBE_20261229/scattering.md) · [Invariant algebra](invariant.py) · [Evolution](flow.py) · [Tail calculation](intervals.py)

## The finite question

Take a released state from [the quantum pump](../HDBLAST_PROBE_20261229/README.md). The pump can remain entangled and no longer acts on the field. Let $a,b_i,c_\alpha$ be the annihilators of the three levels of multiplicities $1,4,9$, and $T^\alpha$ an orthonormal basis of real symmetric traceless four-by-four matrices in the trace inner product. Work in the interaction picture with

$$
 V=A+A^\dagger,\quad A=a^\dagger\sum_\alpha c_\alpha^\dagger b^TT^\alpha b,
 \qquad U=\exp(-i\theta V),\qquad\theta=\int\kappa(\eta)\,d\eta.
$$

The time-dependent factor multiplies a single fixed operator. Each elementary conversion changes the three counts by $\pm(1,-2,1)$. Thus both $N=\sum t_n$ and $E=\sum n t_n$ are conserved and each block is finite. The mean conformal energy changes by $(\Delta,-4\Delta,3\Delta)$ across levels, with $\Delta$ the change in mean $t_1$. This channel cannot generate a net particle excess or supply the work of release.

For the release duration 0.15, an area of 0.15 in less than 0.36 further conformal time requires mean absolute coupling greater than $5/12$ in this convention. This is a necessary condition from [the shell clock](../HDBLAST_PROBE_20261229/clock.md), with no allowance for a separate rotation or readout. We neither derive a coupling nor assume a local action can isolate this channel. See the [local pulse calculation](local.md).

## Reduction by physical rotations

In Bargmann variables let $B$ denote the vector of four creators, $C=\sum_\alpha c_\alpha^\dagger T^\alpha$, and put

$$
 p_k=\operatorname{tr}C^k,\qquad q_k=B^TC^kB .
$$

At fixed $a$-occupation $x$, the vector and tensor degrees must be $t=3N-E-2x$ and $z=E-2N+x$. The initial singlets under independent rotations of each level generally evolve out of that space. Simultaneous $O(4)$ symmetry remains. A basis at these degrees consists of the monomials in $p_2,p_3,p_4,q_0,q_1,q_2,q_3$. The [count by angular characters](obstruction.md) independently checks the dimension. Use $p_0=4$, $p_1=0$ and

$$
 C^4=\tfrac12 p_2 C^2+\tfrac13 p_3 C+
      (\tfrac14 p_4-\tfrac18 p_2^2)I .
$$

With first-mode ladder factors removed, the raising map on polynomials is

$$
 \mathcal A=C:\partial_B\partial_B
 =2\sum_j p_{j+1}\partial_{q_j}
 +4\sum_{i,j}q_{i+j+1}\partial_{q_i}\partial_{q_j}.
$$

Its adjoint before normalization is the directional derivative of $C$ along $BB^T-q_0 I/4$. It sends $p_j$ to $j(q_{j-1}-q_0p_{j-1}/4)$ and $q_j$ for $j>0$ to $\sum_{\ell=0}^{j-1}q_\ell q_{j-1-\ell}-jq_0 q_{j-1}/4$, annihilating $q_0$.

Normalize the first oscillator as usual. At fixed $x$ divide every remaining monomial by $s(t,4)s(z,9)$, where

$$
 s(k,d)^2=2^k\Gamma(1+k/2)\Gamma((d+k)/2)/\Gamma(d/2).
$$

For even $t,z$ this normalizes the input ray $q_0^{t/2}p_2^{z/2}$. Odd arguments are a convenient rescaling. Conjugating $-iV$ by $i^x$ gives a real matrix $K$, with the raising term positive and lowering term negative. Its entries include the first-mode ladder factors and the ratio of output to input scales. The transformed initial rays have sign $(-1)^{x/2}$.

## Propagating bras and kets separately

The monomial basis is not orthogonal. Let $R$ contain the normalized input columns, $G$ the physical Gram matrix and $L=GR$. The radial bra on a homogeneous polynomial is proportional to its Wick average over independent real standard Gaussians for the vector and nine tensor coordinates. Indeed powers of the Laplacian contract every pair of indices, with the same combinatorial factor throughout a fixed degree. Divide by the Wick average of the radial monomial itself and include the input sign. This gives $L$ with $L^TR=I$. Integration by parts first contracts $B$ and then uses the symmetric traceless covariance on $C$. No dense $G$ is needed.

Since $K^TG=-GK$ and count projections $\Pi_x$ commute with $G$,

$$
 H_x=(e^{-\theta K^T}L)^T\Pi_x(e^{\theta K}R)
    = (e^{\theta K}R)^T G\Pi_x(e^{\theta K}R).
$$

The $H_x$ are positive semidefinite and sum to the identity on radial inputs. With pump vectors $v_i$ accompanying those inputs, the block contributes $\sum_{ij}(H_x)_{ij}\operatorname{Re}\langle v_i,v_j\rangle$. The phases from the real representation are already in $L,R$. Independent random phases remove off-diagonal terms. Rotating just the first oscillator by $\pi/2$ multiplies the overlaps by $(-1)^{(i-j)/2}$. Ordinary free evolution changes neither because the two states have the same $E$.

For an independent consistency check, parity anticommutes with $K$ and the input is even. Thus

$$
 2\sum_{x\ \mathrm{odd}}H_x=I-L^Te^{2\theta K}R .
$$

The right side uses a separate propagation. The largest absolute discrepancies for completeness, symmetry, negative eigenvalues and the doubled-area identity were below $7\times10^{-13}$. The [direct Cartesian solver](cartesian_blocks.md) agrees on 268 overlaps through $N=8$ to within $10^{-14}$. The [analytic three-state calculation](../HDBLAST_PROBE_20261229/finite.md) agrees in its sector to within $10^{-14}$. These are numerical checks and do not provide interval arithmetic for the exponentials.

## Omitted states and sign changes

The input has even $N,E$. Propagate all sectors through $N=30$, then those through $N=44$ with simultaneous singlet dimension at most 2,000. This keeps 454 blocks with 139,272 basis vectors in total and at most 1,971 in one block. Dimensions come from enumeration in the solver and a generating function in the tail calculation. Project all inputs through $N=60$. No projected total is renormalized.

For omitted blocks through 60, use the [stationary projection bound](dark.md) separately in each block. A block of weight $w$ and protected weight $D$ can add at most $w-D$ to the odd probability. For the mean, bound each cumulative probability of $t_1$ by overlap with the protected vector and sum. Above 60, the whole remaining weight may be odd. If the three remaining first moments are $r,s,t$, conservation bounds the missing mean change by $[-\min(r,t),s/2]$. This uses $t_1,t_2,t_3\ge0$ in the final state and the fixed conversion vector. The [total moments](../HDBLAST_PROBE_20261229/correlations.csv) are evaluated before imposing any free count cutoff.

The full offset example propagates 99.7487% of the weight. The earlier nine-block lower bound at area 0.15 was 2.6193%. The new numerical interval is 17.68–17.93%. Random phase erasure lowers the interval to 11.15–11.36%. The centered case at area 0.05 still allows either sign for the mean change. At 0.10 it gives $+0.00289$ to $+0.00464$, whereas the infinitesimal coefficient is negative. Continuity then implies at least one reversal for that modeled input, conditional on the numerical signs. No monotone approach to equilibrium follows.

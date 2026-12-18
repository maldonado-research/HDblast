# Counting conversions and accounting for their energy

[Main results](README.md) · [Interactive comparison](https://maldonado-research.github.io/HDblast/pairs/) · [Convergence](convergence.md) · [Replay](verify.py)

## What the calculation measures

The [Hamiltonian](mobile_bounds.md) has two regions of length 9.7, with gaps $d=0,0.25,1,5$. The source moves from the left, with kinetic operator $-\partial_x^2/20$. The two donor states are prepared and both environments start in the ground state. An interaction of strength one acts only inside its region and converts the donor into a pair at the contact site or reverses the process. Each pair uses its own half-line or its own [cubic lattice](cubic.md). These are relative coordinates.

Let $P_{AB}$ denote the probability that both pairs separate in the outgoing free state, summing over the direction of the source. The table gives numerical **probabilities**, averaged with uniform density in incident energy from 4.999 to 5.001. The column headings are the data file prefixes.

| Gap | both | cubic_width | line_wide | cubic_bond |
|---:|---:|---:|---:|---:|
| 0 | 0.001255438 | 0.000661010 | 0.326058915 | 0.219697513 |
| 0.25 | 0.001362687 | 0.000747756 | 0.326311750 | 0.220478783 |
| 1 | 0.001280635 | 0.000683080 | 0.326703221 | 0.220099217 |
| 5 | 0.001377356 | 0.000765220 | 0.326381525 | 0.219669364 |

Here **both** denotes the original calculation with both pairs mobile on half-lines. In column order the hoppings are 0.08, 0.08/3, 0.24 and 0.08. The first two share the narrow band and the last two the wide band. At fixed bandwidth the supports have equal endpoints and matched means for the creation vectors, but different weights inside. For each bandwidth even the largest of the four cubic estimates is below the smallest corresponding half-line estimate. The gap dependence itself need not be monotone.

## Computational method

[The main solver](together.py) works in the free spectral basis. It retains the environment ground atom of endpoint weight $63/64$ and $m$ Gauss–Chebyshev nodes of the second kind. At each node $x$ of weight $w$ the environment energy is $s=65/8+2x$ and the squared endpoint coefficient is $w/(4\pi s)$. For a half-line pair use $n$ nodes with energies $2J(1+x)$ and weights $2w/\pi$. For a cubic pair [moments.py](moments.py) counts closed walks and forms the monic orthogonal polynomials of the adjacency measure by rational arithmetic. The Jacobi matrix eigenvalues $z$ then give kinetic energies $J(6-z)$. The code checks normalized moments to degree $2n-1$ after numerical diagonalization.

There are $(m+1)(n+1)$ local levels per donor including the unconverted state. In each region the other donor and its environment are spectators. For each spectator state, diagonalize the active internal block. With free wave numbers $k$ and active wave numbers $q$ choose positive real or positive imaginary roots. Even and odd solutions on a slab have outward derivative maps $-q\tan(qL/2)$ and $q\cot(qL/2)$ at its face. After rotating each map $D$ to the free basis the scattering matrix in that parity is $(D-ik)^{-1}(-2ik)-I$. Half the sum and half the difference give reflection and transmission. These formulas are used at the sampled nodes. At poles use continuous matching, for example the traveling-wave construction in [the proof](convergence.md).

The source wave is propagated across the gap with $\exp(ikd)$, retaining evanescent amplitudes. Reflection combined with exchanging A and B reduces the two-direction system to two linear solves by GMRES. Recombining restores left incidence. In the exterior only the two ground environments carry a propagating source wave. The maximum two-pair shift is $2(0.96-1/8)=1.67<4.999$ and the minimum energy of an exterior state with an excited environment is $49/8-2/8=5.875>5.001$.

For each outgoing amplitude $y_{ij}$ in a direction the current is $v_{ij}=|y_{ij}|^2 k_{ij}/k_{00}$, with rows for B and columns for A. Index zero denotes an unconverted donor. Aggregate the four exclusive types $0,A,B,AB$ separately for reflection R and transmission T. [The packet driver](both_packet.py) integrates currents first and forms one stationary table from the central node at 5. The suffixes 0, 1, 2 enumerate triples of environment nodes, pair nodes and Gauss–Legendre energy order.

| Band | Coarse | Middle | Fine |
|:--|:--|:--|:--|
| Narrow | 14, 10, 3 | 17, 12, 5 | 20, 14, 7 |
| Wide | 10, 16, 3 | 12, 21, 5 | 14, 26, 7 |

## The energy ledger

Define $N=\mathbf1_{i>0}+\mathbf1_{j>0}$ and use zero kinetic energy for the unconverted state. Each free output obeys

$$
 \underbrace{k_{ij}^2/20-E}_{\Delta K_{\rm source}}
 +\epsilon_i+\epsilon_j-\delta N=0,\qquad \delta=1/8.
$$

The program measures the source change directly from the squared wave numbers. It checks this identity under current weighting at every sampled energy and gap. The outputs below are unconditional averages at contact in environment hopping units, combining both directions. Rounding can affect the last digit.

| Input | A kinetic | B kinetic | Donor surplus used | Source change |
|:--|--:|--:|--:|--:|
| [Half-line narrow](both_packet_energy2.csv) | 0.005062 | 0.005061 | 0.007798 | −0.002325 |
| [Cubic narrow](cubic_width_packet_energy2.csv) | 0.003699 | 0.003689 | 0.005667 | −0.001720 |
| [Half-line wide](line_wide_packet_energy2.csv) | 0.211682 | 0.273887 | 0.127576 | −0.357994 |
| [Cubic wide](cubic_bond_packet_energy2.csv) | 0.160537 | 0.213473 | 0.097037 | −0.276973 |

In filenames, “packet” denotes the uniform average, “single” the stationary result at 5 and “energy” the ledger. [Separate moments](cubic_energy.csv) also report mean pair energies **conditioned** on conversion at 5. A net source loss across these packets does not require a loss on every event.

## Mixing the four distances without assuming their frequencies

Select both source directions together, or reflection or transmission alone. Let $(a,b,c,d)$ now stand for the four unnormalized probabilities of neither, A only, B only and both in that sample. The conditional joint-to-product ratio is

$$
 \frac{(a+b+c+d)d}{(b+d)(c+d)} .
$$

Its difference from one has the sign of $ad-bc$. Always add the primitive currents before conditioning. Ratios do not average linearly.

For classical mixture weights $w_i\ge0$, $\sum_i w_i=1$ over the four gaps, the determinant of the mixture is the weighted sum with weights $w_iw_j$ of

$$
 \tfrac12(a_i d_j+a_j d_i-b_i c_j-b_j c_i).
$$

[mixtures.py](mixtures.py) evaluates all ten unordered pairs with exact fractions from the printed tables. To test a sign, subtract $10^{-7}$ from each directional factor on the desired side, flooring at zero, and add it to each opposing factor. Double this allowance when combining directions. The minimum signed coefficient after these changes exceeds $4.13\times10^{-7}$ across all twelve tests. The pooled and transmitted associations are positive. Reflection alone gives negative association for both narrow bands and positive association for both wide ones. These results cover incoherent mixtures of the four inputs, with a **hypothetical** bound on current errors. They do not interpolate to untested distances, mix different Hamiltonians or cover coherent superpositions.

## Accuracy

[The site implementations](cubic_verify.md) and [half-line control](mobile_two.md) use a different relative-coordinate rule with a pinned zero node, real environment sites, and a direct solve for both directions. The packet comparison uses five equally spaced energies with Boole weights. The environment discretizations are closely related by a factorization explained in [the convergence note](convergence.md). Agreement checks implementations and discretizations of the same physical assumptions.

* The final refinement changed any single current in the stationary and packet tables by less than $3.2\times10^{-8}$, and any energy entry by less than $2.7\times10^{-8}$.
* The separate site calculation differed from the final spectral estimate by less than $3\times10^{-10}$ for any packet or stationary current. Absolute differences for unconditional energy entries at 5 were below $1.4\times10^{-10}$. Packet probability sums on the final primary grids differed from one by less than $4\times10^{-14}$.
* The convergence result gives a rate with uncalibrated constants. None of these numerical checks is a certified bound on the remaining error. Probability conservation alone would permit a calculation with incorrect branching fractions.

[Replay the study](README.md). All data refer to the specified models. No cosmological abundance is inferred.

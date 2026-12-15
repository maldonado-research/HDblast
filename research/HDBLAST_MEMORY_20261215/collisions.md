# Two ways to use the same reservoir

[Guide](README.md) · [All-size proof](crossing.md) · [Independent numerical check](independent.py) · [Interactive comparison](https://maldonado-research.github.io/HDblast/memory/)

Suppose only the momenta and particle types are recorded. How much can a prediction change if an unobserved reservoir remembers which transitions were possible? This comparison keeps both the available states and the single-attempt probabilities from a uniformly prepared reservoir fixed.

## Energy bookkeeping

Use the [massive B grid](../HDBLAST_TRANSFER_20261215/grid.md) with 331 configurations. Initial donor momenta are $2\pi(\pm3/8)$, one in each family. The daughter modes are empty. Each donor can convert into a boson and a fermion or be regenerated. The fermions can scatter into two other species and back. Use the grid's cubic matrix elements and either zero or the original quartic elements. Write $h_{ij}$ for an enabled edge. This specifies two comparisons, one per pairing rule. Always subtract the result **without** scattering from the result **with** scattering.

Write $\delta_i$ for the change of total particle energy from the initial configuration. Give the reservoir a band of energy $20-\delta_i$ containing

$$
D_i=\lfloor n(1-\delta_i/20)^2+1/2\rfloor
$$

states of zero momentum. Configurations of equal energy use the same physical band. The quadratic law and initial reservoir energy are assumptions. At the initial vertex $0$ the label $a$ is uniform on $1,\ldots,n$. All joint basis states $|i,a\rangle$ considered here have the same total bare energy and momentum.

Let $N$ count the converted families, $E$ the total daughter energy including rest energy and redirected particles, $L$ the initial minus remaining donor energy and $W=\delta_i$ the energy drawn from the reservoir. Then $E=L+W$ in every state. Here $W$ is an internal exchange. In the [earlier driven experiment](../HDBLAST_TRANSFER_20261215/grid.md) the particle energy change counted external work.

## Random unitary attempts

Every undirected edge has an independent rate-one Poisson clock in dimensionless time $t$. At a ring choose a matching of size $\min(D_i,D_j)$ between the two bands. Write $K$ for the sum over matched pairs of $|j,b\rangle\langle i,a|$ and its adjoint. Apply

$$
U=\exp(-i\sigma A h_{ij}K),
$$

where $\sigma$ is an independent fair sign and $A$ is an independent exponential variable of mean one. Unmatched states are unchanged. Each rotation commutes with the total bare Hamiltonian. A single isolated pulse with this integrated strength, switched off at both ends, also has zero net switching work since the expectation of $K$ is constant throughout it. In the stochastic model attempts are instantaneous. The timing, randomization and selection of edges are externally specified. There is no accounting here for the cost of building that controller.

Averaging over the sign cancels the new off-diagonal entries of any diagonal input in the joint basis. Thus the ensemble evolves exactly as a classical population process. Within an eligible pair either direction has rate

$$
 b_{ij}=\int_0^\infty e^{-A}\sin^2(Ah_{ij})\,dA
 =\frac{2h_{ij}^2}{1+4h_{ij}^2}.
$$

* **Aligned.** Pair equal indices up to the smaller multiplicity, retaining the same matching on every visit. The label never changes.
* **Fresh.** Independently permute the two lists before matching on every attempt. A specified input label participates with probability $\min(1,D_j/D_i)$. Therefore the system alone is a Markov chain with rates $b_{ij}\min(1,D_j/D_i)$ for *any* conditional label distribution. No reset after a successful reaction is required.

For a uniform conditional label at a given vertex, the aligned rule has the same one-attempt system probabilities. Conditioning on earlier events, even on the absence of a reaction, can destroy that uniformity. The [stationary limits](stationary.md) differ. [Adding occasional label permutations](crossing.md) makes the equilibria agree while preserving the opposite energy signs for a finite interval.

## Two diagnostics of the hidden label

**Waiting for the first change of particle configuration.** From either donor there are three possible conversions. Their rates before label restrictions are $1/3,1/4,1/4$ from squared amplitudes $1/2,1/4,1/4$. Only the split with the boson moving opposite the donor requires positive energy from the bath. It costs $\delta_+=1.00884298\ldots$ and is available for $a\le d=\lfloor n(1-\delta_+/20)^2+1/2\rfloor$. The two high-cost channels together contribute $1/2$. With $p=d/n$ the probabilities of no system jump by time $t$ are

$$
S_{\rm aligned}(t)=p e^{-5t/3}+(1-p)e^{-7t/6},\qquad
S_{\rm fresh}(t)=e^{-(7/6+p/2)t}.
$$

The initial slopes coincide. For $0<p<1$ strict convexity gives a higher survival probability with aligned labels at every positive time. The curvature difference at zero is $p(1-p)/4$. In the three examples $d=14,58,361$ for $n=16,64,400$. This diagnostic works before scattering is even accessible.

**Erase the label at the midpoint.** Redistribute each vertex's probability uniformly across its own band once at $t/2$. This changes no particle occupations or energies at that instant. Let $R$ be the probability of returning to vertex 0 at time $t$, including paths that never left, and $R_{\rm erase}$ the corresponding probability after this intervention. For aligned labels, denote the microstate probabilities at half time by $q_{ia}$ and their sums by $q_i$. Then

$$
 R-R_{\rm erase}= n\sum_{i,a}(q_{ia}-q_i/D_i)^2.
$$

Indeed, if $T$ is the symmetric half-time propagator, $v$ the indicator of the initial vertex and $P$ the orthogonal projector onto uniform labels at each vertex, then $q=Tv/n$. The difference is $v^T T(I-P)Tv/n$. For fresh pairings erasure has no effect on subsequent vertex probabilities. At $n=16,t=31/8$ the aligned deficits computed with all labels are 0.00303943 without scattering and 0.00287359 with it. These diagnostics distinguish the two specified rules in a simulation. They do not uniquely identify an unknown reservoir.

This construction addresses a finite reservoir coupled to prepared particles. It does not derive the donors, the clock, a thermalization rate or the expansion history from a higher-dimensional source.

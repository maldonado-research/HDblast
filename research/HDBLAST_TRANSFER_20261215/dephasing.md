# Does the extra energy survive loss of phase coherence?

[Overview](README.md) · [Coherent calculation](resonant.md) · [Numerical and exact checks](dephasing.py)

In a two-donor model the answer depends on **what the noise distinguishes** and **when it acts**. Consider the same reversible reactions and zero initial daughter populations as in the coherent calculation. Here phase information can be lost during the pulse. The scattering comparison holds the noise model fixed.

| Phase information lost | Without scattering | With scattering | Meaning of the limit |
|---|---:|---:|---|
| None, equal link strengths | 50% | 43/68 ≈ 63.24% | Mean over a growing range of completed exposures |
| Which of the five occupations is present, any nonzero scattering | 50% | 3/5 = 60% | Limit at large exposure |
| Only the number of conversions, any nonzero scattering | 50% | 5/8 = 62.5% | Limit at large exposure |

The entries are expected daughter energies divided by the initial donor energy. The last two rows assume a positive dephasing rate per unit exposure. For very weak scattering, reaching those limits can take a very long time. They give no guarantee at a particular finite exposure. A finite comparison follows below.

## What is being measured?

In the ordered basis $0,1,1',2,d$ the unit conversion links are $0\leftrightarrow 1$, $0\leftrightarrow 1'$, $1\leftrightarrow 2$ and $1'\leftrightarrow 2$. The link $2\leftrightarrow d$ redirects the two fermions with strength $\ell$. Call the real symmetric adjacency matrix with these weights $H$. The free Hamiltonian is $2E I$ and the daughter fraction observable is $O=N/2$, with $N=\operatorname{diag}(0,1,1,2,2)$. The density matrix starts at $|0\rangle\langle0|$. In exposure $x$ the evolution is

$$
 \frac{d\rho}{dx}=\mathcal L\rho=-i[H,\rho]+\nu(\mathcal P\rho-\rho).
$$

Here $\mathcal P\rho=\sum_j P_j\rho P_j$ for orthogonal projections resolving the identity. Use rank-one projectors for **occupation** dephasing. For **count** dephasing use the spectral projections of $N$, preserving coherences within the pairs $(1,1')$ and $(2,d)$. This is a phenomenological model of random unrecorded measurements at rate $\nu$ per exposure. In the [momentum example](noisy_shell.md) the physical rate is $\nu\gamma a_m g(t)$, so the noise stops with the interaction.

No mean energy enters this matched model through the drive or noise. To see this even for count dephasing, put $\Gamma=\operatorname{diag}(1,-1,-1,1,-1)$. Then $\Gamma H\Gamma=-H$. Entrywise complex conjugation followed by conjugation with $\Gamma$ preserves the equation and the initial state. Hence $\rho=\Gamma\rho^*\Gamma$ and likewise for $\mathcal P\rho$. The real expectations of $H$ in both states vanish. Thus the drive power and the noise contribution to the mean energy derivative vanish separately. This bookkeeping excludes any cost of preparing the donors or generating the noise.

## Why the two noisy limits differ

For any eigenmatrix $A$ with purely imaginary eigenvalue, taking the real part of its Hilbert–Schmidt inner product with $\mathcal L A$ gives $-\nu\|(I-\mathcal P)A\|_{\rm HS}^2=0$. Thus $A$ is block diagonal. With occupation dephasing, the commutator then has zero diagonal and must vanish. The diagonal entries are equal along each link. The reachable component has five vertices with scattering and four without.

Count dephasing preserves the symmetric one-pair state $s=(1+1')/\sqrt2$ as the sole accessible one-pair direction. The chain in $0,s,2,d$ has links $\sqrt2,\sqrt2,\ell$. The blocks are now $0$, $s$ and $(2,d)$. The off-block commutator forces $A_{00}=A_{ss}=A_{22}$ and $A_{2d}=A_{d2}=0$. The diagonal commutator is then zero, and for $\ell>0$ the last link forces $A_{dd}=A_{22}$. With zero scattering drop $d$.

In each reachable space only a scalar stationary matrix remains. Hilbert–Schmidt contraction rules out growing Jordan terms, so the state approaches the normalized identity there. Taking the trace against $O$ gives the last two rows. The counting of accessible states explains the increase. These uniform states do not determine a temperature or show that a realistic bath thermalizes the particles.

## A finite guarantee

Set $\ell=1$ or $0$ and $\nu=1$ with occupation dephasing. In each reachable space let $\mu$ be the limiting fraction. The [integer check](dephasing.py) supplies Hermitian matrices $Z$ by giving both parts of $200 Z$ and verifies the adjoint equation

$$
 i[H,Z]+\mathcal P Z-Z=O-\mu I .
$$

Integrate its expectation from 0 to $X$ to get the mean fraction for completed pulses with uniform final exposure,

$$
 \overline F_X=\mu+\frac{\operatorname{Tr}(Z\rho(X))-Z_{00}}{X}.
$$

Without scattering $Z_{00}=25/200$ and the maximum absolute row sum is at most $75/200$. With scattering the values are $34/200$ and at most $166/200$. The row bounds control the operator norm. The gain is therefore at least $1/10-5/(4X)$, or **8.75 percentage points** at $X=100$. Direct integration and matrix exponentiation give 49.875% and 59.830% respectively. For count dephasing the corresponding numerical means are 49.875% and 62.301% rounded. The integer certificate applies to occupation dephasing only.

## Further checks

* [Weak scattering](slow.md) derives the exposure scale $1/\ell^2$ at fixed positive $\nu$ and bounds the error through the whole transition.
* [Restoring momentum states](noisy_shell.md) gives a gain above 8.5 percentage points in the specified finite box. It also shows why a fixed physical dephasing rate can suppress conversion on this time scale.
* [Fixed physical rate](kinetic.md) follows the longer pulse needed in that case. Off resonance, the noise can exchange energy with the system. Both the gain and its source must be checked.

[Plenio and Huelga](https://arxiv.org/abs/0807.4902) study how dephasing can aid transport in a different network with dissipation. [Bressanini, Benedetti and Paris](https://arxiv.org/abs/2204.01836) analyze how the type of decoherence affects continuous-time quantum walks on graphs. The comparison here changes a reversible scattering link at a given dephasing rate. It does not establish that increasing noise enhances energy transfer.

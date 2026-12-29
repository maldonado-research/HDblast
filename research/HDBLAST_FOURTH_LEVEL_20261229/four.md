# Following one pair through thirty oscillators

[Study](README.md) · [Construction](coupling.py) · [Propagation](four.py) · [Error estimate](omission.py) · [Checks](verify.py) · [Results](pair.csv)

**Allowing odd counts does not erase the radial pair in the weak finite pulses tested.** Take the [polynomial switch](clock.md) on four complete levels, with the fourth initially empty. Look for the normalized radial pair in the four frequency-two oscillators with every other field oscillator empty. Call that field state $e=|0200\rangle$. Leave the disconnected pump unread. This is a stricter event than finding the same pair while ignoring the other levels.

| Area | Lowest lower estimate for the strict event | Readout on level two alone |
|---:|---:|---|
| 0.001 | 0.0489082 | Above the free thermal ceiling |
| 0.005 | 0.0384972 | Above the free thermal ceiling |
| 0.015 | 0 | Inconclusive from this estimate |
| 0.030 | 0 | Inconclusive from this estimate |

Each minimum uses all twelve released inputs, the three durations and the entire delay interval $0\le d\le0.36-T$ at free energy cutoff $K=26$. For a common-temperature free product on level two the probability of this one normalized two-particle state is $q^2(1-q)^4$, with $q$ the oscillator Boltzmann factor. Its maximum is $16/729$ at $q=1/3$. Mixing temperatures cannot raise it. The stricter event lower-bounds the marginal probability, so the excess also lower-bounds trace distance. The [radial observable](clock.md) gives a separate, stronger comparison at area 0.005 and covers a broader class. Neither comparison tests all symmetry-constrained equilibrium states.

**Reverse the experiment.** Start with the pure pair alone and ask if levels two and four end with odd counts. At $T=0.20$, area 0.005, the [propagation table](four_error.csv) gives 0.00435205 at $K=26$. Subtracting 0.027918 from its square root before squaring leaves more than 0.00144. Thus this channel can operate at finite strength. This pure input is a diagnostic, distinct from the twelve pump preparations. The [weak calculation](odd.md) uses the actual prepared inputs.

## Angular reduction

Use the [three-level conventions](../HDBLAST_UNMEASURED_20261229/smooth.md), $H_0=\sum_n nN_n$ and $V=\int{:}\phi^4{:}\,d\mu$ with normalized measure on the unit three-sphere. Use free-vacuum normal ordering. Both $H_0$ and $V$ preserve rotations and total number parity. Inversion preserves the parity of $N_2+N_4$. On this even, rotation-singlet sector $H_0$ takes even values. No separate conservation of number or energy is imposed on $V$.

Identify the sphere with SU(2). A normalized harmonic basis at frequency $n$ is $\sqrt n$ times the spin-$(n-1)/2$ representation matrix. Left and right rotations act in a representation and its dual. At the identity point the creation part is $D^\dagger=\sum_n D_n^\dagger$ with $D_n^\dagger=\sum_m a^\dagger_{n,mm}/\sqrt2$ and $[D_n,D_n^\dagger]=n/2$. Between singlets the matrix element of the local quartic is independent of point. To obtain the integrated matrix, embed retained singlet columns by $I$ and form $P_k=D^k I$. Then

$$
 V_K=\sum_{k=0}^4 {4\choose k} P_{4-k}^\dagger P_k .
$$

The construction only lowers energy before the inner products. This avoids a spurious boundary from powering a truncated coordinate matrix. The even SO(4) singlet spaces have dimensions 492, 1,668 and 3,063 at $K=20,24,26$. The point operator needs additional intermediate sectors.

### Building those sectors

Use twice-spin labels throughout the algorithm. Separate the scalar occupation $x=N_1$ and write $t=(N_2,N_3,N_4)$. For a species $j=n-1$ the symmetric power character is obtained from the product of $(1-u z^m w^p)^{-1}$ over both weights $m,p=-j,-j+2,\ldots,j$. Extract the desired power of $u$. Subtract weights two units higher in each coordinate by successive finite differences to count irreducible copies. Combine species with the two SU(2) triangle rules.

For child labels $L$ and parent labels $B$, the annihilator removing species $j$ factors into left and conjugate right Clebsch–Gordan coefficients coupling parent then removed particle to child, and a matrix $A_j(B)$ on copy indices. Stack all allowed parents. Summing the squared matrix elements gives $A_j^\dagger A_j=t_j I$. To construct $G_{jh}=A_j A_h^\dagger$, commute the removed $j$ past a created $h$. The commutator gives the identity for equal species. The remaining block with row parent $B$ and column parent $A$ is

$$
 \sum_Z R_{\rm L}R_{\rm R}
 A_h(t-e_j,B\to Z)^\dagger A_j(t-e_h,A\to Z) .
$$

Here $e_j$ reduces the occupation by one in the corresponding subtraction. Each $R$ is the overlap of $((Z,j)A,h)L$ and $((Z,h)B,j)L$ at maximal final magnetic number. The function **swap** computes it directly by summing four coupling coefficients. Start with the first occupied species $h$. Since $G_{hh}/t_h$ is an orthogonal projector, its range eigenvectors times $\sqrt{t_h}$ give $A_h$ up to an immaterial basis choice. Recover $A_j=G_{jh}A_h/t_h$. The code checks the projector spectrum and the norm identities recursively.

A product of separately radial states is built by adding normalized invariant pairs. If the final occupation of the added species is $b$, the two reduced creation matrices through $(j,j)$ acting between singlets receive the factor $n/\sqrt{b(b+n^2-2)}$. The numerator comes from the normalized two-spin scalar contractions, the denominator from the norm of adding a bosonic radial pair. At the identity point only the diagonal subgroup singlet in equal labels $(l,l)$ is needed. Its vector is $\sum_m|m,m\rangle/\sqrt{l+1}$. Contracting the two Clebsch–Gordan coefficients against it gives the reduced map to $(p,p)$ times $\sqrt{(l+1)/(2(p+1))}$. The frequency-one map has factor $\sqrt{x/2}$.

## Bounding all omitted energies

For a singlet $y$, let $Q$ keep energies above $K$. Rotational averaging projects the point quartic $W={:}(D+D^\dagger)^4{:}$ onto singlets when acting on $y$. Energy projections commute with rotations, so

$$
 \|QVy\|^2\le\|Q_{\rm even} W y\|^2=y^\dagger G y
$$

where the right side keeps even energies above $K$. It can overestimate leakage by including nonsinglets. Compute it without explicitly building all output states. Put $D(z)=\sum_n z^nD_n$, $F(z)=\sum_n n z^n/2$. With real formal variables, commuting the point annihilators gives

$$
 e^{aD^\dagger} e^{aD} z^{H_0} e^{bD^\dagger}e^{bD}
 = e^{abF(z)} e^{aD^\dagger+bD^\dagger(z)}
 z^{H_0} e^{bD+aD(z)} .
$$

Between retained columns take $(4!)^2$ times the coefficient of $a^4b^4$ and sum eligible powers of $z$. For $k$ contractions put $r=4-k$ and $S_{ij}[u]=[z^u]D^iD(z)^j I$. For independent incoming annihilation counts $i,m=0,\ldots,r$ add

$$
 {4\choose k}^2 k! {r\choose i}{r\choose m}
 ([z^\ell]F^k)\ S_{i,r-m}[u]^\dagger \Pi_E S_{m,r-i}[v]
$$

for each intermediate energy projector $\Pi_E$ with $E+u+v+\ell$ eligible. The two counts can differ because coherences between particle numbers survive. A preliminary diagonal-only estimate failed the explicit point-oscillator comparison. The released calculation includes the cross terms. For even $K$ and four levels, three or more annihilations gain at most $4-3=1$ energy unit, so neither incoming leg with that many removals can reach the next even energy. This shortcut is used only for the corresponding tail. The general construction permits eight removals.

## Evolution and error propagation

Time reversal of the real symmetric polynomial gate gives $U^\dagger e=\overline{Ue}$ since $e$ is real and the pulse is symmetric about its midpoint. Propagate this detector using the [degree-20 piecewise Taylor method](../HDBLAST_UNMEASURED_20261229/smooth.md). On a step of scaled length $h$ use the local variable $z\in[0,1]$ and denote the vector polynomial by $Y$. In the equation $Y'=ih(TH_0+\theta g V_K)Y$, integrate the unmatched coefficients of orders 20 through 26 in norm, each divided by its order plus one. For the omitted states Cauchy–Schwarz bounds the integrated residual by

$$
 h\theta\sqrt{\left(\int_0^1 g\,dz\right)
                   \left(\int_0^1 gY^\dagger GY\,dz\right)} .
$$

The polynomial $g$ is evaluated at the global scaled time of that step. The integrands have degree at most 46, within 24-point Gauss–Legendre exactness. Sum both residuals over steps to get $\delta$. Unitary evolution bounds the vector error by $\delta$ via variation of constants. This also bounds the forward pure-pair error. The estimates presume exact arithmetic and the stated unitary dynamics.

[Projection onto the launch](fold.py) contracts the detector without renormalizing it, retaining pump amplitudes. With $\lambda$ the [largest field eigenvalue](../HDBLAST_UNMEASURED_20261229/speed.csv), the error in the square root of the detector probability is at most $\sqrt\lambda\,\delta$ by the operator norm of the square root of the reduced state. Free delay preserves that eigenvalue, and projective dephasing cannot increase it. The [harmonic table](four_modes.csv) gives $p_K(d)=z_0+2\mathrm{Re}\sum_{h>0}z_h e^{-2ihd}$. The zero term is the energy-dephased answer. The joint column also dephases total number. [Delay bounds](pair.py) use 256 equal intervals, increasing the grid extrema outwards by $\Delta^2\sum_{h>0}8h^2|z_h|/8$ before the square root, with $\Delta$ the spacing. Clamp lower amplitudes to zero.

The estimates exclude roundoff, sparse matrix pruning, preparation error and additional harmonic levels. They test one choice of field, switch and cutoff in angular frequency. They cannot establish a particle bath or a source in the bulk.

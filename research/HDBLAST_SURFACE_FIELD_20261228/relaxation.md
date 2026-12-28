# Can elastic scattering erase the difference?

[Table checks](audit.py) · [Independent linear program](distance.py) · [Modes](feedback.md)

## Compare equal energies

Use only the final free interval of each reference run. In conformal units let $N_n$ be the occupation of **one** real oscillator, $E=\sum n^3N_n$ and $C=\sum n^2N_n$. The sums include all $n^2$ standing waves at level $n$. Define a reference by $B_n=(\exp(bn)-1)^{-1}$ with positive $b$ chosen to give the same energy on the same $1\le n\le M$ grid. Energy is strictly decreasing from infinity to zero with $b$, so the choice is unique. The bath would have physical temperature $1/(Rb)$ in natural units. It has zero chemical potential.

Normalize energy fractions as $p_n=n^3N_n/E$ and $q_n=n^3B_n/E$. The total variation $D=\frac12\sum |p_n-q_n|$ measures the fraction of energy that must change levels to match the comparator. This comparison uses mean spectra. It is distinct from a distance between probability distributions for a complete quantum measurement.

| Input, 512 levels | $E$ | $C$ | Planck count | $D$ | Lowest $D$ at fixed $C,E$ |
|---|---:|---:|---:|---:|---:|
| A | 35.62540 | 3.73483 | 8.49142 | 0.56475 | 0.32049 |
| B | 35.62069 | 3.73424 | 8.49057 | 0.56496 | 0.32051 |

## A sharp constraint on redistribution

For a deficit $d=(C_{\rm Planck}-C)/E>0$, every candidate spectrum $x$ must satisfy $\sum(q_n-x_n)/n=d$. If $t$ is the distance of $x$ from $q$, a first bound is $d\le t(1-1/M)$. One can do better because there is little thermal energy at level one.

Start from $q$. To lower the count as much as possible for a given moved fraction, put all the added energy at $M$. Take the removed energy first from level 1, then 2, and so on. Indeed, moving any addition toward larger $n$ weakly decreases the count, and exchanging a removal at larger $n$ for an available one at smaller $n$ does the same. Stop at the first $j$ such that $\sum_{n\le j}q_n(1/n-1/M)\ge d$. Thus
$$
 D_{\min}=\sum_{n<j}q_n+
 \frac{d-\sum_{n<j}q_n(1/n-1/M)}{1/j-1/M}.
$$
The construction attains the bound on nonnegative energy fractions subject only to those two moments. Here $j=4$ for both sources. A separate linear program minimizes the sum of positive deviations from $q$ under both constraints. Its optima agree to within $2\times10^{-11}$ in this run. The extremal spectrum need not be reachable by any microscopic dynamics. Adding levels above 512 changes the optimization problem.

## Which scattering would conserve the count?

The evolution used for the tables is quadratic in the new field. To isolate one possible next step, suppose that after release the field instead has a weak, spatially constant conformal quartic self-interaction. In conformal time on the round three-sphere consider its normal-ordered exactly resonant part in the free basis. A term destroying one quantum and creating three would require $n_1=n_2+n_3+n_4$. The product of three harmonics of degrees $n_i-1$ has degree at most $n_2+n_3+n_4-3=n_1-3$, two below $n_1-1$. This follows by multiplying their homogeneous harmonic polynomials in four dimensions and restricting to the sphere. Orthogonality kills the spatial integral. The reverse term vanishes as well. Four creations or four annihilations cannot conserve positive frequency. The surviving two-in, two-out terms commute with both free energy and total number, including their inverse processes.

Consequently **even arbitrary redistribution preserving both means leaves at least 32% of the energy distribution unmatched** here. This is conditional on the grid, state and comparator. A gas with chemical potential, species exchange, higher orders or number-changing reactions is outside the conclusion. The available conformal time could be too short for resonance averaging. Finite-duration terms, broken symmetry and a changing mass during the pulse also require separate treatment. No collision rate has been computed. See [conformal flow on the sphere](https://arxiv.org/abs/1608.07227) and [quantum resonant dynamics](https://arxiv.org/abs/1808.09173) for context.

## What an ideal measurement would tell us

Condition on each deterministic mean-field history. The free outgoing state factors in a real harmonic basis into squeezed vacua, each with $r=\operatorname{asinh}\sqrt{N}$. The recursion from its annihilation condition gives no odd counts and
$$
 P(2k|r)={2k\choose k}\frac{\tanh^{2k}r}{4^k\cosh r}.
$$
Its variance in count is $2N(N+1)$. Multiplication of independent generating functions gives
$$
 P_{\rm empty}=\exp[-\tfrac12\sum n^2\log(1+N_n)],\qquad
 {\rm Var}(E)=2\sum n^4 N_n(1+N_n).
$$
Input A gives $P_{\rm empty}=0.15922$ and relative energy deviation 1.08567. One field has large fluctuations, even in the integrated free energy. Independent identical copies on that same history would require 118 copies to bring this ratio below 10%, keeping the **total** gravitational weight fixed. They would still share the same spectral mismatch. This scaling does not control local stress fluctuations or shared metric noise.

Two idealized, equal-prior binary tests illustrate the difference between identifying a state and identifying a source. Assume one complete, noiseless readout of all real oscillator numbers with the same basis and no subsequent collisions.

* Against an independent thermal product state at the matched energy, decide thermal if any count is odd. Its probability of producing only even counts is $\prod_n[1+\exp(-bn)]^{-n^2}$, about 0.00113 for either comparator. This rule is about 99.94% accurate under the two specified distributions.
* For A versus B, summing the square roots of the two probabilities uses $\sum_k {2k\choose k}z^k/4^k=(1-z)^{-1/2}$. The affinity is $\exp(-L/2)$ with $L=\sum n^2\log\cosh(r_{An}-r_{Bn})$. Cauchy–Schwarz applied to the sum and difference of square roots bounds the total variation of the **measurement laws** by $\sqrt{1-\exp(-L)}$. For the tabulated spectra $L\simeq2.6084\times10^{-6}$. The best number-only decision succeeds with probability at most $(1+\sqrt{1-\exp(-L)})/2$, about **50.081%**.

The second bound is conditional on the tabulated values. Shell discretization and model uncertainty have no statistical error bars here. Neither test describes an available astronomical measurement. Phases, additional fields, repeated realizations and imperfect detectors change the inference problem.

# Can one oscillator look thermal while the whole field does not?

[Code](single_mode.py) · [32 comparisons](single_mode.csv) · [Global energy bound](counts.md) · [Phase readout](phase.md)

**Yes in a redistribution experiment.** At the lower receiver match for B, the particle-count distribution of the lowest oscillator is initially 0.4211 in total variation from the thermal law at the same global mean energy. Uniform redistribution within energy sectors reduces that distance to 0.00411. Yet the distribution of **total** energy remains at least 0.324 from the canonical law. At the original threshold the single-oscillator discrepancy stays above 0.077 for that mode even with full redistribution.

This is a deliberately nonlocal channel. It need not be attainable through local scattering or respect the full angular state. One oscillator extends over the sphere. Agreement of a few number marginals would establish neither local thermal equilibrium nor a plasma.

## A rate benchmark with a fixed energy budget

After the last activation through radius 4, leave the free spectrum and the gravitational trajectory unchanged. In the free interaction picture, replace each energy and count-parity block by the maximally mixed state with the same block weight, dropping off-block coherences. Denote this trace-preserving map by $T$. It is an average over unitaries within blocks with independent block phases. Its transitions within each block are symmetric, allowing forward and inverse changes in count. It preserves every energy probability and hence the homogeneous mean free energy and pressure used here. The free state occupies only even counts at even energies. Further restrictions such as an exact angular singlet are ignored.

For a hypothetical nonnegative reset rate $\Gamma$ per unit receiver proper time, take

$$
 \dot\rho=\Gamma(T\rho-\rho),\qquad
 \rho(\tau_4)=\lambda\rho_f+(1-\lambda)T\rho_f,\qquad
 \lambda=e^{-D},\quad D=\int_{\tau_f}^{\tau_4}\Gamma\,d\tau .
$$

This follows from $T^2=T$. The variable $D$ is the expected number of complete randomizations for a Poisson process. It is not a two-body collision count. For $k=d\log R/d\tau$, $D/\log(4/R_f)$ is the average of $\Gamma/k$ weighted by $d\log R$.

Let $D_p(e)$ count all occupation configurations at integer energy $e$ and count parity $p=0,1$. For one distinguished standing wave at level $n$, remove $j$ quanta. This is a bijection between configurations with at least $j$ quanta in that wave and the unrestricted configurations at the residual energy and shifted parity. Thus

$$
 {\Pr}_T(N_n\ge j)=
 \sum_{e\ \mathrm{even},\,e\ge nj} P_f(e)
 \frac{D_{j\bmod 2}(e-nj)}{D_0(e)} .
$$

The two generating functions for $D_p$ are half the sum and half the difference of $\prod_{n\le512}(1\mp x^n)^{-n^2}$. Their coefficients use integer arithmetic. A direct enumeration checks the bijection through energy 8 for one level-one and four level-two oscillators. Successive survival differences give the probability masses. The input marginal is a squeezed standing wave with only even counts. The reference is the ordinary geometric probability $(1-e^{-\beta n})e^{-\beta nj}$ at the inverse temperature matching the original global mean energy, without parity conditioning. We test number probabilities. In the fully randomized state the reduced oscillator is also diagonal.

## Numerical results

The tolerance of 0.01 in total variation is a diagnostic choice. Require each of four separate marginals, one wave from each of levels 1, 2, 5 and 10, to reach it at radius 4. This is weaker than a joint law. The rate column uses the largest required depth among the four.

| Preparation | Level-one distance before | After full randomization | Slowest level | Required mean $\Gamma/k$ |
|---|---:|---:|---:|---:|
| B lower | 0.4211 | 0.00411 | 1 | 104.64 |
| B middle | 0.4171 | 0.00779 | 2 | 89.42 |
| B upper | 0.4094 | 0.00795 | 2 | 58.51 |
| A lower | 0.4205 | 0.00403 | 1 | 115.49 |
| A middle | 0.4162 | 0.00764 | 2 | 114.65 |
| A upper | 0.4087 | 0.00759 | 2 | 60.30 |
| B reference | 0.3965 | 0.07745 | 1 and 2 fail | unreachable |
| A reference | 0.3967 | 0.07744 | 1 and 2 fail | unreachable |

As a function of $\lambda$ the distance is convex. When the fully randomized endpoint passes, bisection finds the largest admitted survival fraction. When it fails, we check that the right derivative there is positive, excluding a better intermediate mixture in the tested cases. The calculation merges counts 96 and above into one bin. This can reduce the distance by at most the smaller of the two tail probabilities. That loss plus the discarded global energy tail is below $10^{-12}$ per row before floating-point error. Tightening the tolerance by $10^{-10}$ moves the finite required depths by less than $2\times10^{-7}$. The rates are conditional numerical estimates.

## The cost to a phase measurement

Suppose A and B share the same $D$ and the same free basis. A clock-independent decision can first average over the unknown free phase. Convexity of trace distance gives

$$
 P_{\rm energy}\le P_{\rm opt}(D)
 \le P_{\rm energy}+e^{-D}(P_{\rm block}-P_{\rm energy}).
$$

The lower bound measures the unchanged energy. The upper bound uses the fact that after $T$ the two states differ only by their energy probabilities because both have even count. At the lower match, satisfying all four marginal tests for both inputs at a **common depth** requires at least the B depth 3.904. The original gap between 59.34% and 51.65% then shrinks to at most 0.16 percentage points. Equal integrated depths need not mean equal rates, since the release times differ. If the two channels differ, this particular bound need not apply. An energy-preserving unitary known to the observer also differs from this unobserved mixture of unitaries.

Run python3 -IB single_mode.py in this directory. The next physical test is to replace the assumed randomizations with angular-momentum-resolved interactions, and measure both the reduced states and their coherence on the available expansion interval.

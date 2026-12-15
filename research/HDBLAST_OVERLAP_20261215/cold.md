# Can an empty bath receive energy from every allowed initial state?

[Study guide](README.md) · [Energy tests](stress.md) · [Fermion calculation](fock.md) · [Two-mode results](crossover.csv) · [Checks](cold.py)

**The empty-bath limit changes the mixing problem.** Suppose the heavy particles have different energies. Require a local equation that respects Pauli exclusion, has the exact thermal occupations at every positive temperature and has a finite limit as the bath cools. The cold equation is then one-way in energy in a precise sense. This constrains the **amplitudes**, even when the measured diagonal rates are unchanged.

A two-state example starts with both heavy states filled and no radiation. After five isolated lifetimes, about **9.1%** of the particles remain with a bath held at zero temperature. With the same empty start, allowing the bath to warm on the scale of the level spacing can instead leave about **44%**. Both percentages refer to the two-state model below. Neither is a prediction for the early universe.

## 1. The problem with a direct replacement of the energy

At fixed momentum let $h$ be a positive diagonal matrix of one-particle energies. The occupation is a matrix $0\preceq F\preceq I$. Use the free particle energy $\operatorname{tr}(hF)$ and credit the bath with its loss, with no external work during the collision. In the absence of a gain term, the bare rate law $\dot F=-i[h,F]-\{R,F\}/2$ removes power $\operatorname{tr}(\{h,R\}F/2)$. Even $R\succeq0$ need not make this power positive.

For two energies 1 and 2 and a rate matrix of all ones, an allowed rank-one occupation gives power $(3-\sqrt{10})/2<0$. This fails a test for **arbitrary** initial occupations at the empty boundary. It does not imply that the offending state occurs in a specific history. The previous common-mass rule measured energy with a scalar on each shell, which avoids this particular issue. See [the matrix conditions](stress.md) for a positive alternative and the price it pays in coherence.

## 2. A necessary cold limit, with a coherent correction allowed

In units with $\hbar=k_B=1$, consider the more general finite-dimensional equation

$$
 \dot F=-i[h,F]+A-LF-FL^\dagger,\qquad
 R=L+L^\dagger,\quad 0\preceq A\preceq R .
$$

Here $L=R/2+iK$ includes a Hermitian phase correction $K$. The two inequalities keep both $F$ and $I-F$ positive by variation of constants. The coefficients may depend on the bath temperature $T$. Assume at each $T>0$ that $f_i=(1+e^{h_i/T})^{-1}$ gives a stationary diagonal covariance and that $L(T)$ tends to a finite $L_0$ as $T\downarrow0$ with energies fixed. The result uses stationarity alone in addition to the stated inequalities and limit. It does not assume convergence to the stationary state.

The diagonal equations fix $A_{ii}=R_{ii}f_i$, so $A\to0$. For $h_i>h_j$,

$$
 L_{ij}+L_{ji}^* f_i/f_j=A_{ij}/f_j,\qquad
 |A_{ij}/f_j|\le\sqrt{R_{ii}R_{jj} f_i/f_j}.
$$

Both terms containing a small ratio vanish. Thus **$(L_0)_{ij}=0$ for $h_i>h_j$**. Sorted by increasing energy, the drift is block upper triangular. If $K=0$ it is Hermitian too and must be block diagonal. With $K$ allowed, a surviving off-block entry of $R_0$ forces an entry of the same magnitude in $L_0$ above the diagonal. Within a degenerate block the anti-Hermitian part is unconstrained by this argument.

A useful consequence is the exact cold power matrix
$$
 W_0=hL_0+L_0^\dagger h=R_0\circ M,\qquad M_{ij}=\min(h_i,h_j).
$$
The identity includes equal energies. The matrix $M$ is the Gram matrix of interval indicators $\mathbf1_{[0,h_i]}$. The entrywise product is therefore positive semidefinite and every allowed occupation has nonnegative cold power. For distinct sorted energies let $\delta$ be the smallest successive gap including the gap from zero. The factorization of $M$ into cumulative sums of increments gives $M\succeq(\delta/4)I$, since first differences have operator norm at most two. Thus $W_0\succeq(\delta/4)\operatorname{diag}(R_0)$, strictly positive for positive diagonal rates. The estimate deteriorates as a gap closes.

These conclusions require a limit from strictly positive temperatures. At exactly zero temperature alone, the stationary covariance is zero and supplies no triangularity condition. A vacuum model that cannot be obtained by this limit may still be appropriate in another regime.

## 3. An explicit family

Let $\Gamma$ be any fixed positive semidefinite matrix of rates. Put $D_i=\sqrt{f_i(1-f_i)}$. For $T>0$ choose

$$
 A_{ij}=\Gamma_{ij}\sqrt{f_if_j},\qquad
 B_{ij}=\Gamma_{ij}\sqrt{(1-f_i)(1-f_j)},\qquad
 R=A+B,\qquad L_{ij}=R_{ij}\frac{D_i}{D_i+D_j}.
$$

Here $B$ denotes the loss matrix, separate from the resolution cap in the expansion tests. Both gain and loss are positive by congruence, $L+L^\dagger=R$ and $R_{ii}=\Gamma_{ii}$. Writing $x_i=e^{-h_i/(2T)}$ gives $D_i=x_i/(1+x_i^2)$ and direct substitution yields $Lf+fL^\dagger=A$. At zero temperature take the continuous limit. In increasing energy order the off-block entries of $L_0$ above the diagonal are $\Gamma_{ij}$, those below vanish, and each diagonal block is $\Gamma/2$ restricted to that block. The [finite fermion proof](fock.md) also checks thermal symmetry of the bath generator for this construction.

The warm power is $\operatorname{tr}[(hL+L^\dagger h)F]-\operatorname{tr}(hA)$. A warm bath can supply energy to the gas. A fixed-temperature free-energy inequality follows by the [relative entropy argument](stress.md), replacing $R/2$ by $L$ in the propagator. No kinetic derivation of this particular $K$ has been assumed.

**The expansion estimates cannot be imported automatically.** Even for a rank-one $\Gamma$, the correction $K$ can be of order the width for arbitrarily small but resolved energy gaps. The [split-energy bounds](split.md) require a separate bound on population transfer between jumps. A new phase term must satisfy that bound or be included explicitly in a revised proof.

## 4. Two limits that disagree

Take energies $1-d/2,1+d/2$, $0<d<2$, and all four entries of $\Gamma$ equal to $\gamma$. Start from $F=I$. In the fixed cold bath the triangular amplitude generator has diagonal $\gamma/2+ih_i$ and an upper off-diagonal entry $\gamma$. Exponentiating it gives, with $x=\gamma t$,

$$
 \frac{\operatorname{tr}F}{2}=e^{-x}\left[1+\frac{x^2}{2}
 \operatorname{sinc}^2\left(\frac{d x}{2\gamma}\right)\right],
 \qquad \operatorname{sinc}z=\frac{\sin z}{z}.
$$

Take $T$ to zero first and then let $d$ decrease to zero. At $x=5$ the result approaches $13.5e^{-5}\simeq0.0909623$. At exact degeneracy first, $L=\Gamma/2$ and one combination is protected. Cooling then gives $(1+e^{-10})/2\simeq0.5000227$. The difference comes from the coherent drift selected by the thermal constraint. It is not a discontinuity at fixed positive temperature.

## 5. Let the initially empty bath warm

Use a static box with $d=10^{-6}$, $\gamma=10^{-3}$. There is no expansion or new production. Put $V(0)=0$ and evolve the bath energy $V$ with the removed power. The total is $V+\operatorname{tr}(hF)=2$. Prescribe the radiation relation $T=\theta(V/2)^{1/4}$, so $\theta$ sets the temperature if all the energy is transferred. The zero row below is the ideal cold reservoir. This is a prescribed equation of state, not a derivation of thermal equilibrium.

For $\theta\le0.001$, $e^{-h_i/T}<10^{-434}$ at positive temperatures along these examples. Define a reduced equation by omitting those exponential corrections but keeping the ratio of the two exponentially small $D_i$. Equivalently $A=0$, $R=\Gamma$ and
$$
 \frac{L}{\gamma}=\frac12\begin{pmatrix}1&1+u\\1-u&1\end{pmatrix},\qquad
 u=\tanh\frac{d}{4T},\qquad u(0)=1 .
$$
The omitted corrections to coefficients are exponentially small in the stated range. This is a numerical exercise in the reduced model. Its cold power and conservation are exact. In units of $\gamma$ the power matrix has diagonal $1\mp d/2$ and off-diagonal $1-du/2$. It is positive for $u\ge(d/2)/(1+\sqrt{1-d^2/4})$, satisfied throughout this scan. Since $F$ stays positive the bath energy never decreases and never exceeds two. The determinant obeys $\det F=e^{-2x}$.

| $\theta/d$ | Particle fraction at $x=5$ | Bath energy fraction |
|---:|---:|---:|
| 0 | 0.0909621 | 0.9090379 |
| 0.1 | 0.0936464 | 0.9063536 |
| 0.25 | 0.1693006 | 0.8306995 |
| 0.5 | 0.3236047 | 0.6763954 |
| 1 | 0.4393449 | 0.5606552 |
| 2 | 0.4832770 | 0.5167231 |
| 10 | 0.4993290 | 0.5006710 |

[All eleven settings](crossover.csv) were computed using [real density-matrix equations](cold.py) and independently with [complex amplitude propagation](crossover_check.py) on a grid in $x^{1/4}$. Both integrate the power and test energy conservation, positivity and the determinant. The solutions agree within $2\times10^{-9}$ in the two fractions. Numerical refinement is not a rigorous error bound. The sensitivity to a temperature comparable to a **gap**, even far below both particle energies, is a property of this generator. Whether a bath formed from the actual decay products gives this behavior is open.

## Context

Coherent terms in nonsecular thermal equations have precedents. See [Ding, Li and Lin](https://arxiv.org/abs/2404.05998) on Gibbs samplers, [Pei and collaborators, especially Eq. 38](https://arxiv.org/html/2611.24911v1) on a nonsecular construction and [Boubakour and collaborators](https://arxiv.org/abs/2606.13504) on the thermodynamics of other rate prescriptions. Each treatment has its own balance assumptions and energy convention. No microscopic error estimate or claim of priority follows here. The two-state calculation supplies no evidence for a higher-dimensional origin or a measured cosmic temperature.

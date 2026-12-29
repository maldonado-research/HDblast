# What pays for release?

[Conditional propagation](alternate.py) · [Independent results](alternate.csv) · [Main release calculation](switch.py) · [Inputs](pulses.csv)

When the coupling decreases, the bare mass term contributes **nonpositive** work in this model. Removing the frequency subtraction contributes positive work. For the displaced fourteen-oscillator example and a smooth switch of duration 0.15, their contributions are about −28.56 and +41.68. The difference contains information about quadrature fluctuations during release. A control released from the unexcited joint ground already gives positive work.

## A weighted bound from the switch itself

Use conformal time $t$ measured from the start of release. Let $d_n=n^2$ be the number of real oscillators at level $n$ and $y$ the pump coordinate. At time $t$ write $p_t(y)$ for the probability density of $y$. Use the field state conditional on $y$ to define

$$
 Q_n(y,t)=\frac{1}{d_n}\sum_{i=1}^{d_n}\langle q_{ni}^2\rangle_y,
 \qquad
 P_n(y,t)=\frac{1}{d_n}\sum_{i=1}^{d_n}\langle \pi_{ni}^2\rangle_y.
$$

Conditioning is a way to evaluate joint expectations. No measurement or collapse is inserted into the trajectory. Multiplet symmetry gives equal moments within a level and zero first moments. The frequency is $\omega_n=\sqrt{n^2+g(t)^2y^2}$. The explicit $g$ dependence of each oscillator Hamiltonian comes from $(\omega_n^2 q_{ni}^2-\omega_n)/2$. For nonincreasing $g\ge0$ define the positive weight

$$
 d\mu_n=-\frac{g\dot g\, y^2}{2\omega_n}\,d_n p_t(y)\,dy\,dt,\qquad
 S=\sum_n\int d\mu_n,\qquad r_n=2\omega_n Q_n .
$$

At fixed $y$, the first factor is $-\partial_t\omega_n/2$. Thus the two work contributions along the **same trajectory** are

$$
 B=-\sum_n\int r_n\,d\mu_n\le0,\qquad
 W_{\rm raw}=B+S,\qquad W=W_{\rm raw}+G .
$$

Here $B$ is the bare term, $S$ comes from the operator subtraction and $G$ is the initial joint ground energy. The final addition of $G$ reflects changing the energy origin from the coupled ground to the free ground. Dropping an operator term from the dynamics would change the trajectory. This identity alone cannot predict that distinct experiment. A sudden jump uses the frozen state with $-\tfrac12d\omega_n$ integrated from the initial frequency down to $n$.

If $S>0$, normalize the weights by $S$ and write $\delta=W_{\rm raw}/S$. The mean of $r$ is $1-\delta$. As $r\ge0$,

$$
 \Pr_\mu(r<1)\ge\max(0,\delta).
$$

Every positive mixture of coherent states at the instantaneous frequency has $r\ge1$. Positive $\delta$ rules out that description at all settings simultaneously. Here a setting consists of the time, pump coordinate and level. The weight differs from the probability of detecting a particle. In particular, a static reference chosen at the final frequency would test a different quadrature ratio.

There is also a lower bound on the mean conditional occupation in these weights. The oscillator uncertainty relation yields $Q_nP_n\ge1/4$, so

$$
 \nu_n=\frac{P_n+\omega_n^2 Q_n}{2\omega_n}-\frac12
 \ge \frac{r_n+1/r_n-2}{4},\qquad
 \mathbb E_\mu\nu\ \ge\ \frac{\delta^2}{4(1-\delta)} .
$$

The last step uses convexity for positive $r$. These statements refer to canonical quadratures. For the finite radial approximation the script evaluates the projected quadratic operators themselves in oscillator states embedded in Fock space. Squaring already truncated first-moment operators need not give those moments.

## Comparison at fixed resolution

Source B, coupling 10, three complete harmonic levels. Both offsets have the same starting ground. The release duration is either zero or 0.15, with $g(t)=10\cos^2(\pi t/(2T))$ for $T>0$. The numbers are from the independent 192-step calculation, rounded to the nearest displayed digit.

| Initial state for release | Duration | Bare $B$ | Subtraction $S$ | Raw work | Deficit $\delta$ | Occupation floor |
|---|---:|---:|---:|---:|---:|---:|
| Ground | 0 | −20.592 | 31.141 | 10.549 | 0.33875 | 0.04338 |
| Ground | 0.15 | −22.715 | 31.741 | 9.026 | 0.28437 | 0.02825 |
| Centered pulse | 0 | −15.006 | 21.171 | 6.165 | 0.29118 | 0.02990 |
| Centered pulse | 0.15 | −15.089 | 19.834 | 4.745 | 0.23924 | 0.01881 |
| Displaced pulse | 0 | −23.472 | 35.951 | 12.479 | 0.34711 | 0.04614 |
| Displaced pulse | 0.15 | −28.563 | 41.680 | 13.117 | 0.31470 | 0.03613 |

The smooth switch costs less than the sudden one after the centered pulse. For the displaced pulse the cost increases. The sign of this change depends on the state. The deficit is already substantial in the ground control. It cannot by itself identify an arriving pulse or establish a thermal population. The direct weighted mean occupation is in **count** in [the table](alternate.csv), alongside the Jensen lower bound **count_floor**. Both concern the switching interval. Neither is the final free particle number.

## Independent propagation

Run **python3 -IB alternate.py** here with NumPy and SciPy installed. Add **--write** to regenerate the table. The script imports no code from the main solver.

* Keep the same 95 interior pump points, half-width 5.25 and radial basis sizes 12, 9 and 9. Each state has 92,340 amplitudes. In the radial Fock basis construct full conditional matrices for $\tfrac12(\sum_i\pi_{ni}^2+\omega_n^2\sum_i q_{ni}^2-d_n\omega_n)$ at each pump point. This combines both kinetic and potential terms of the field. Compute the ground with a matrix-free real symmetric ARPACK solve. The ground energy agrees to better than $10^{-10}$.
* Use a dense sine matrix to evolve the pump kinetic energy. Evolve each frozen conditional field block via its eigendecomposition along with the local pump potential. Use a seven-stage symmetric composition of midpoint Strang maps, with coefficients from [Yoshida](https://doi.org/10.1016/0375-9601%2890%2990092-3). The composition is sixth order for sufficiently smooth input. Threshold crossings and interpolated data preclude assuming that rate here.
* Reconstruct the radius by cubic spline. For each positive segment of the saved $F$, interpolate its cube root, extrapolate one sample outward at both ends, check negative values there, clip at zero and cube. This preserves a smooth approach to the threshold. Integrate trace work and radius work at the conditional substeps. For smooth release, integrate the two signed work terms and the weighted count separately by Simpson quadrature. For abrupt release, integrate the frozen-state expressions analytically. For example the contribution to the count numerator per oscillator at fixed $y$, before the probability weight, is $[P_n\log(\omega_n/n)+Q_n(\omega_n^2-n^2)/2-(\omega_n-n)]/4$ using the initial frequency.

**Checks.** The two step counts are 96 and 192 for launch and again for nonzero release. With 192 steps, the largest discrepancy in launch excitation, trace work or expansion work is below $3.02\times10^{-5}$. Across the six release cases the largest discrepancy from [the primary calculation](release.csv) in pump energy, free energy, calibrated work or purity is below $2.45\times10^{-5}$. The nine [field moments](moments.csv) per case agree within $3.75\times10^{-6}$. The largest absolute launch work residual falls from about $2.01\times10^{-4}$ to $3.60\times10^{-5}$. The corresponding smooth release work residual falls from $1.22\times10^{-6}$ to below $7.59\times10^{-8}$.

The comparison shares the finite spatial basis and the supplied wave histories. It independently tests the ground solve, quantum propagation, work and release observables. It does not independently solve the gravitating shell or bound the errors of higher harmonics, radial truncation or the physical subtraction prescription.

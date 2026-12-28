# What can a particle or energy measurement distinguish after release?

[Mode occupations](outgoing.csv) · [Release windows](release_windows.csv) · [Counting statistics](counts.csv) · [Decision tests](decisions.csv) · [Resolved counts](affinity.csv)

**A single energy cut separates the reference receiver from the retuned alternatives far more readily than it identifies the source.** A second result concerns collisions. If they conserve the free conformal energy exactly, the field retains a measurable difference from a global canonical ensemble at every temperature, even if the collisions can change particle number.

## The experiment

Use the [coupled mean histories](../HDBLAST_SURFACE_FIELD_20261228/feedback.md), 320 radial cells, 512 complete multiplets, one real scalar and total weight $\xi=10^{-4}$. The [earlier expansion comparison](../HDBLAST_INDUCED_EXPANSION_20261228/comparison.md) found two receiver factors $r_-=0.902523304556051$ and $r_+=0.9188443174187179$ for which B matched A's reference mean percent change in expansion between radii 3.5 and 4. Include $r=0.91$ as an intermediate control. The unmodified threshold is $r=1$.

At $R=4$ each run has passed its last sampled active interval through emitter proper time 0.400. On this free segment measure the particle number $C$ or free conformal excitation energy $E$ over the whole sphere. These commute. In this model the corresponding radiation density is $\xi E/R^4$. Subsequent free redshifting leaves the laws of $C,E$ unchanged. We condition on a deterministic trajectory that includes backreaction of the **mean** stress. The readout excludes metric fluctuations, local detector effects and any response to the measurement.

Consider equal prior probabilities for A at $r=1$ and B at one of the three reduced thresholds. A common decision rule selects A when $E\le122$. The analogous number rule selects A when $C\le12$. Both cutoffs were chosen on these calculations.

| B factor | $P_B(E\le122)$ | Energy rule accuracy | Number rule accuracy | Best energy accuracy, same receiver | Resolved occupations, same receiver, upper bound |
|---|---:|---:|---:|---:|---:|
| Lower match | 0.002242 | 97.85% | 99.79% | 51.65% | 57.57% |
| 0.91 | 0.004439 | 97.74% | 99.78% | 51.85% | 53.59% |
| Upper match | 0.023858 | 96.77% | 99.61% | 51.34% | 53.02% |
| 1, control | 0.959311 | 50.00% | 50.00% | 50.01% | 50.09% |

The last two columns use A and B at the **same** $r$. Bounds are rounded upward. They expose how strongly the comparison depends on the receiver. All entries refer to one ideal measurement within a specified pair of models. They carry no observational significance.

For laws $P,Q$, the optimal equal-prior accuracy is $(1+D)/2$ with total variation $D=\sum_j[P_j-Q_j]_+$. For the reference A versus the upper match, $D_E\simeq0.935453$ and $D_C\simeq0.992186$. The indicated cuts attain those differences to numerical precision and do at least as well on the other two reduced factors. No single rule using just that same scalar readout can improve the worst-case accuracy over these three factors beyond this precision. The statement does not extend to other receiver settings or to joint measurements.

## Exact law given the final occupations

Let $N_n$ be the mean population per real standing wave at level $n$, $a_n=n^2/2$ and $q_n=N_n/(1+N_n)$. Multiplying the [single-oscillator squeezed laws](../HDBLAST_SURFACE_FIELD_20261228/relaxation.md) over $n^2$ independent copies gives

$$
 G(x,y)=\left\langle x^{C/2}y^{E/2}\right\rangle
 =\prod_{n=1}^{512}\left(\frac{1-q_n}{1-q_nxy^n}\right)^{a_n}.
$$

Thus both readouts are even. For $p_{kj}=P(C=2k,E=2j)$, the vacuum weight is $G(0,0)$, all other $p_{0j}$ vanish, and logarithmic differentiation gives

$$
 k p_{kj}=\sum_n a_n\sum_{h=1}^{\min(k,\lfloor j/n\rfloor)}
 q_n^h p_{k-h,j-nh}.
$$

The two marginal recursions follow by setting one variable to one. The means are $\sum n^2N_n$ and $\sum n^3N_n$, and $\operatorname{Cov}(C,E)=2\sum n^3N_n(1+N_n)$. For reference A there is a 15.92% chance of no excitation and a 28.83% chance of exactly one pair. Its median $E$ is 26 and its 95th percentile is 112. For B at the lower match those percentiles rise to 436 and 716. No Gaussian sampling is involved.

To bound the performance of a complete readout of all standing-wave occupations let $s_{in}=\operatorname{asinh}\sqrt{N_{in}}$ for histories $i=A,B$. The classical affinity is $\mathcal B=\exp[-\tfrac12\sum_n n^2\log\cosh(s_{An}-s_{Bn})]$. Cauchy–Schwarz gives $D\le\sqrt{1-\mathcal B^2}$. This bound uses magnitudes alone. A phase-sensitive measurement requires a separate analysis.

## Can a reaction that changes the count restore equilibrium?

After release let $H_0=\sum_{n,i} n \hat N_{ni}$. If $[U,H_0]=0$ then $U$ commutes with every spectral projector of $H_0$. Every energy probability survives, even for resonant processes changing $C$. The same argument applies to channels with Kraus operators preserving each energy sector. Conservation of the **mean** alone is insufficient. The timing or strength of a sector-preserving process cannot remove an energy-law discrepancy.

Compare against the zero-chemical-potential Gibbs law at any positive inverse conformal temperature $b$. Project it onto even $C$ and even $E$ to remove the simple parity difference. With $D_j$ the number of even-count configurations of energy $2j$, its energy probabilities are

$$
 g_b(j)=D_j e^{-2bj}/Z_b,\qquad
 Z_b=\frac14\sum_{s,t=\pm1}\prod_{n=1}^{512}
 (1-st^n e^{-bn})^{-n^2}.
$$

Extract $D_j$ as the coefficient of $z^{2j}$ in $\frac12\sum_{s=\pm1}\prod_n(1-sz^n)^{-n^2}$. Counting all particles in each configuration gives the sector mean by inserting $\sum_n n^2s z^n/(1-sz^n)$ into each summand before extracting and dividing by $D_j$.

| Input | Mean $E$ | Mean $C$ | TV at matched mean $E$ | TV lower bound for all $b$ | Mean $C$ uniform within sectors | Required net rate ratio |
|---|---:|---:|---:|---:|---:|---:|
| A reference | 35.63 | 3.73 | 0.398 | 0.350 | 7.77 | 1.65 |
| B reference | 35.62 | 3.73 | 0.398 | 0.350 | 7.77 | 1.69 |
| B lower match | 449.35 | 52.19 | 0.338 | 0.324 | 56.99 | 1.18 |
| B 0.91 | 517.27 | 46.29 | 0.475 | 0.452 | 62.89 | 3.09 |
| B upper match | 360.42 | 36.90 | 0.434 | 0.408 | 47.91 | 1.69 |

These are distances between **energy measurement laws**, distinct from distances between mean spectra. To bound every $b$, partition $[0.8b_*,1.2b_*]$ into 200 equal cells, with $b_*$ chosen for matched mean energy in the doubly projected comparator. For each $j$, $\partial_b^2\log g_b(j)=-\mathrm{Var}_b(E)\le0$. Thus on a cell $[a,c]$ the TV is at least

$$
 \sum_{j=0}^{2500}[\min(g_a(j),g_c(j))-P(E=2j)]_+.
$$

On the hotter exterior use $\max_j(F_P-F_{g_{0.8b_*}})$ and on the colder exterior $\max_j(F_{g_{1.2b_*}}-F_P)$ over the same retained CDF cuts. This follows because the Gibbs CDF increases with $b$, its derivative being minus the covariance of a lower-tail indicator with $E$. Take the minimum of all these bounds. The argument covers the continuous temperature range. Its numerical evaluation uses floating point.

Repeating with only even $E$ imposed, thereby retaining odd counts too, gives lower bounds above **0.318 across all eight runs**. This also bounds the distance from ordinary unprojected Gibbs energy probabilities, since removing odd energies and renormalizing can only increase their overlap with an even-supported law.

An alternative comparison preserves the initial energy probabilities and averages uniformly over even-count Fock configurations *within each energy*. This is an illustrative ensemble. It ignores further restrictions such as angular momentum, coherence and reaction selection rules. For its target count $C_t$, suppose the sole number change is through $2\leftrightarrow4$ with net forward event rate $J$ per receiver proper time, $\dot{\bar C}=2J$ and $k=\dot R/R$. Starting at release $R_f$, the required average is

$$
 \left\langle \frac{J}{k\bar C}\right\rangle_{\log R}
 =\frac{\log(C_t/\bar C_f)}{2\log(4/R_f)} .
$$

This is a requirement on a hypothetical kinetic model. No such rate was computed. The implemented free field has $J=0$, and the [exact resonant quartic truncation](../HDBLAST_SURFACE_FIELD_20261228/relaxation.md) conserves particle number as well. The global test leaves open local equilibration, ensembles with other conserved quantities, nonresonant work and coupling to additional species.

## How much energy mixing would be necessary?

To leave the previous constraint, a candidate must change energy probabilities. Let $\Pi_e$ project onto free conformal energy $e$. Split the post-release Hamiltonian in receiver proper time as

$$
 H_d=\sum_e\Pi_e H\Pi_e,\qquad V_{\rm mix}=H-H_d.
$$

Assume differentiable unitary evolution of a normalized pure state, a well-defined propagator $U_d$ for $H_d$, finite variances and $\hbar=1$. In the interaction picture $U_d^\dagger\psi$ has the same energy probabilities as $\psi$. Its derivative orthogonal to the instantaneous state has norm $\mathrm{sd}_\psi(V_{\rm mix})$ by the Schrödinger equation. The [projective path length](https://doi.org/10.1103/PhysRevLett.65.1697) therefore bounds the endpoint angle $\theta=\arccos|\langle\psi_f|U_d^\dagger\psi\rangle|$, where $\psi_f$ is the field state at release. The trace distance of these pure states is $\sin\theta$ and bounds the change in energy probabilities in TV. If a target law starts at distance at least $d$ and the final tolerance is $\epsilon$, the triangle inequality gives

$$
 \int_{\tau_f}^{\tau_4}\mathrm{sd}_{\psi(\tau)}(V_{\rm mix}(\tau))\,d\tau
 \ \ge\ \arcsin([d-\epsilon]_+).
$$

Use the smaller of the two Gibbs bounds per run for $d$. At $\epsilon=0$, B at $r=0.91$ requires an integral of at least about 0.469, or a proper-time **average spread** above 4.53 in model units over the available interval of 0.104. The B reference requires about 0.357 integrated, or 0.79 on average. These necessary bounds use the simulated durations. Large backreaction can change those durations. The spread concerns the evolving state and has energy units. It is neither a collision rate nor a sufficient condition for equilibration.

## Reproduction and limits

Run the following in this directory with Python 3.10 or later. Only the first script requires NumPy, SciPy and the two neighboring source and field studies plus the expansion matches.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB outgoing.py
python3 -IB counts.py
python3 -IB count_check.py
python3 -IB phase_control.py
~~~

[Outgoing modes](outgoing.py) checks that the final coupling vanishes and records the final active and first subsequent inactive sampled radii. A cubic spline of the signed activation function locates the crossing between them. Later reactivation beyond the run or between samples remains possible. [Counting code](counts.py) checks the joint recursion against the energy law through $E=48$ and both marginal means and variances. It keeps coefficients through 5000 without rescaling. For either marginal the missing probability is bounded by $e^{-50}G(1,e^{0.02})$, since $C\le E$. This evaluates below $5.2\times10^{-16}$ here. [Independent checks](count_check.py) count Bose configurations directly through $E=24$ and use 60-digit convolution for the decision cuts. Maximum absolute CDF disagreement was below $2\times10^{-15}$. These checks concern arithmetic on finite spectra. They provide no physical error bars or continuum extrapolation.

[Complex-mode checks](phase_control.py) use the [alternate propagation](phases.py) on [four grids](phase_control.csv). They recover the reference cuts, distances and affinity bounds within $2\times10^{-14}$ and agree with the energy and number bounds in [the phase comparison](limits.csv) within $2\times10^{-15}$. Keeping both cuts fixed, the worst energy-rule accuracy over the three reduced B factors varies from 96.7608% to 96.7726% across the runs with changes to radial resolution, level cutoff or time step. The corresponding number-rule accuracy stays above 99.60%. The Gibbs bounds and rate estimates use only the reference discretization.

# Can an oscillator charged earlier supply the late trigger?

At radius 3, give the low-frequency emitter of study #219 a finite store of energy. How much of that energy can it deliver after radius 120? We used the recorded proper times and radii of the four expanding #216 runs. In this test the adjacent emitter follows the shell radius, its proper angular frequency is 4 and its coupling is 2 throughout. Energies of the oscillator are per mirror copy per unit solid angle in the parent units. The measured expansion takes about 7.91 proper time units. [Parent trajectories](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.json) · [Late emitter equations](../../HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/emitter/circuit.py)

| Early electrical boundary | Early energy per copy | What reaches radius 120 on the eightfold center background? |
|---|---:|---|
| Open, initially at rest | 0.0006 | Energy of $7.14\times10^{-11}$ |
| Perfect negative reflection, initially at rest | 0.0006 | Energy of 0.00058886. Its actual displacement and velocity trigger radiation majority 1.698 time units after connecting it to the receiver. |
| Imperfect negative reflection, $O=-0.75 I$ | 0.03105, with selected initial phase | Energy of 0.0006 with the oscillator instantaneously at rest, matching the previously tested late trigger by construction |

The individual trajectories in the table use cubic Hermite interpolation of $\log a$ through the measured radii 3, 6 and 120 with their measured expansion rates as slopes. A second calculation holds the mean expansion rate fixed on each of the two intervals and exponentiates its exact oscillator matrix. It gives 0.03112 for the last row. The all-phase open-source bound below uses just the two time intervals, their radius ratios and the plateau energy floor. It applies across histories obeying those constraints. [Inputs](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Numerical results](results.json)

## Source transfer and its expansion work

Write $z=(x,u)$ for the oscillator's energy quadratures, with $U=x^2+u^2$, and let $H=\dot a/a$. Model the early receiver by the real, memoryless reflection law $O=\eta I$, $-1\le\eta\le1$. With $I=-g u/\sqrt{2a^3}$ and $X=I+O$, the source equations reduce to

$$
\dot z=\begin{pmatrix}-H/2&\omega\\-\omega&H/2-\gamma\end{pmatrix}z,
\qquad \gamma=\frac{g^2}{2}(1+\eta).
$$

In particular, negative unit reflection enforces $X=0$ at the adjacent port. This ideal short isolates the oscillator from net radiative losses. The source can still exchange work with the expanding geometry. With any early phase the pooled two-copy balance is

$$
2U_f+g^2(1+\eta)^2\int u^2dt
+g^2(1-\eta^2)\int u^2dt
-2\int H(u^2-x^2)dt=2U_i .
$$

The two positive terms are the far-side radiation and net receiver-port energy. For the at-rest shielded center example the two-copy expansion work is $-2.23\times10^{-5}$. The code checks this ledger as a matrix identity on the entire initial phase plane. It also verifies $\det\Phi=\exp(-\gamma\Delta t)$ for the transfer matrix $\Phi$. The squares of its singular values give the worst and best remaining energy fractions over all initial phases. For the open center example their range is $1.17\times10^{-7}$ to $1.55\times10^{-7}$. Inverting the transfer for a required *particular* late state, $z_f=(\sqrt{0.0006},0)$, needs early energy about 5111 in the open model. This inverse calculation uses a fixed spectator background and diagnoses the scale of the shortfall. Such a large perturbation would invalidate that background as a physical solution.

## Bound for every initial phase of an open source

Use a constant lower bound $h$ for $H$ in each radius interval. Since $e\ge V=0.111$ and $\mu\ge0$ on the regular expanding plateau, the parent constraint implies $h=\sqrt{V(2+V)-a_i^{-2}}$ is admissible from its initial radius $a_i$. A second, looser bound in the JSON uses only expansion, $h=0$. Put $c=(\gamma-h)/(2\omega)$, $P=\left(\begin{smallmatrix}1&c\\c&1\end{smallmatrix}\right)$ and $D=\mathrm{diag}(1,-1)$. The equation gives

$$
\frac{d}{dt}(z^TPz)=-\gamma z^TPz-(H-h)z^TDz,\qquad
|z^TDz|\le \frac{z^TPz}{\sqrt{1-c^2}} .
$$

The assumption $|c|<1$ holds for every interval used here. Integrating yields the factor $\exp[-\gamma\Delta t+(\log(a_f/a_i)-h\Delta t)/\sqrt{1-c^2}]$ on this quadratic form. At radius 6 the metric changes. Its two eigenvectors are fixed, so the largest ratio of the corresponding eigenvalues bounds that change. The endpoint comparisons to $U$ use $1\pm |c|$. Applied to the four trajectories with $\eta=0$, this gives $U_{120}/U_3<2.689\times10^{-7}$, independently of the initial phase and the unrecorded motion between anchors. [Parent expansion assumptions](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.md)

## Can feedback after radius 120 rescue the open oscillator?

The late wall starts from the published resting false state with electromagnetic sheet density $S_0$. Let $W=\dot q^2/2+V(q)-V(0)+S+R$, with sheet density $S$ and radiation $R$. The #219 wall and source may exchange waves arbitrarily within their reciprocal, zero-flight-time boundary condition after connection. Their equations give

$$
\frac{d}{dt}\left(W+\frac{2U}{a^3}\right)
=-2X^2-\frac{4H}{a^3}(u^2+2x^2)
-3H\left[\dot q^2+\tfrac43(S+R)\right]\le0 .
$$

This uses the expanding branch, nonnegative sheet and radiation, the inherited separately conserved dust and scalar kinetic terms, and no additional incident wave or independently supplied energy. Since kinetic, sheet, radiation and residual oscillator energy are nonnegative at the saddle, reaching it requires $\Delta V\le S_0+2U_{120}/a_{120}^3$. Even granting this low-frequency emitter the **entire** original #216 launch energy of about 0.978 at radius 3, the right-hand side is below $9.42\times10^{-13}$ on every run. The shallower ordinary barrier costs $1.777\times10^{-12}$ and the axial barrier $5.997\times10^{-12}$. This rules out both late crossings in the open-source scenario, including subsequent feedback. The 0.978 comparison is a generous hypothetical allocation. The parent high-frequency source had already expended energy before radius 3.

## What protection and release establish

For the ideally shorted source we initialized $z_3=(\sqrt{0.0006},0)$ on all four interpolated trajectories, carried both quadratures to radius 120 and connected those same states to the full late #219 axial receiver. First saddle times ranged from 0.437 to 0.482 and first radiation-majority times from 1.554 to 1.698 in shell proper time after release. The integrated late horizon was 3. The precharged energy supplies a trigger. The bulk of the late radiation comes from conversion of the receiver's assumed metastable potential. [Late receiver dynamics](../../HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/transition/model.py)

For an imperfect shield the same radius-3 launch energy and rest phase give a measurable tolerance. At $\eta=-0.99$ both preparations reach radiation majority on both radial grids, between 1.647 and 1.833 units after connecting the late receiver. At $\eta=-0.95$ only the half-positive preparation reaches majority, near 2.54. At $\eta=-0.90$ neither preparation crosses. For the missed crossings, the energy on the left of the monotonicity identity, divided by the axial barrier, falls below 0.145 by time 3. The crossing then stays energetically inaccessible on any subsequent regular expanding continuation of this isolated reciprocal system. The reported bound uses the potential difference evaluated directly as a quartic polynomial to avoid cancellation near the false minimum. These samples bracket distinct outcomes for each preparation and establish a finite tolerance to leakage.

The early impedance, charging at radius 3 and the switch to the late receiver at radius 120 are imposed. A physical switch could carry energy and excite additional fields. The early source is a spectator on each recorded trajectory, the late wall is initialized at its recorded endpoint, and any earlier emitted radiation is assumed to escape or be absorbed outside the late receiver's energy inventory. Finite-distance coherent echoes, a different early receiver, frequency changes, source backreaction and a model that transfers the original pulse into this store can change the result. These calculations measure the conditions for delayed energy delivery in the effective circuit. Determining how the store is charged and how a physical switch both isolates and releases it remains open.

From this directory, run `python -I check.py --output results.json` with NumPy and SciPy in a checkout containing the cited parent files.

## Transport from launch through the original 5D evolution

A distinct control removes the freedom to choose an oscillator phase at radius 3. Launch an additional isolated, low-frequency oscillator at the original radius 2 with $U=0.0006$ and zero velocity. Keep its port coupling at zero. The stored energy evolves through the original contraction, bounce and expansion. This oscillator is a separately budgeted spectator. Its launch energy is assumed available in addition to the pre-existing high-frequency apparatus.

The C++ replay augments the original #216 integrator with two passive unit quadratures and the quadratic expansion-work integrals. Every original Runge–Kutta stage supplies its own $H$ to these equations. Both initial basis vectors evolve in parallel. For any launch angle $\theta$, the matrix in `carried.json` gives $(x,u)=\Phi(\cos\theta,\sin\theta)^T$ in units of $\sqrt{U_{\rm launch}}$. Thus $U_{120}=U_{\rm launch}(x^2+u^2)$ and the emitted polarity follows from the sign of $u$. The late simulation uses that carried phase. The independent determinant and expansion-energy matrix checks apply to all initial phases.

The replay also audits a density-based switch which can only be armed after the old wall field exceeds 0.04. It measures the largest field in the unaveraged neutral sector, the first accepted time above 0.04, and the minimum neutral energy density once above it. In the averaged regime this density is $mJ/a^3$. The field named `max_pre_gate_leak` reports the positive fractional undershoot of the onset density during the armed interval. A zero value means the density switch stayed closed throughout the sampled interval. Each audit includes the endpoint, and the original scalar, electromagnetic, geometry and neutral endpoint quantities must agree with their archived values. These are checks on the numerical trajectories. The finite steps only bracket the first field crossing. [Native replay](carry.py) · [Transferred quadratures and clock diagnostics](carried.json)

On the eightfold center launch, a resting oscillator carries energy 0.00057026 and phase $-1.06997$ radians to radius 120. On the eightfold half-positive launch it carries 0.00062757 and phase $+1.15253$. Maximum determinant and expansion-work matrix residuals over both grids are $2.2\times10^{-13}$ and $3.3\times10^{-13}$. The largest field reached before the neutral handover is below 0.030001. On the subsequent armed interval, the lowest recorded densities exceed $1.4619\times10^{-9}$ on all four trajectories.

Rebuild the native control with `python -I carry.py --output carried.json --jobs 2` from this directory. It uses the C++17 compiler, NumPy, the original generated solver stored in study #219, and the inherited headers and boost table listed in the study's input hashes.

## Fixed-total launch control

The matched allocation reruns the original high-frequency bulk emitter with its two modal displacements multiplied by $\sqrt{1-U_{\rm slow}/U_0}=0.99969324$ at fixed preparation angle. Its calibrated reference fluence becomes $0.0615(1-U_{\rm slow}/U_0)=0.06146227438$, with $U_{\rm slow}=0.0006$ assigned to the isolated low-frequency oscillator at rest. This debits the old source by 0.06134% of its per-copy launch energy. The code checks the resulting high- and low-frequency launch energies sum to the original budget.

All four redistributed launches reach radius 120 with the density clock still closed. The high-frequency source starts with 0.97751515 per copy. The table follows the low-frequency system from rest using the measured geometry of each eightfold run.

| Original source preparation | Neutral density at radius 120 | Low-frequency energy at radius 120 | Low-frequency phase at radius 120 | Phase shift from the original-background control |
|---|---:|---:|---:|---:|
| Center | $1.46723\times10^{-9}$ | 0.000570504 | $-1.07676$ radians | $-0.00679$ radians |
| Half-positive | $1.48631\times10^{-9}$ | 0.000626318 | $+1.17553$ radians | $+0.02300$ radians |

The largest fourfold-to-eightfold phase difference across the redistributed pair is 0.00161 radians. The associated energy differences are below $5.9\times10^{-8}$ per copy. The redistribution preserves the distinction between the two prepared phases and changes the receiving wall field as well. The late tests use those corresponding full native endpoint fields and source quadratures.

The comparison assumes local proper energies per unit solid angle can be allocated between the nearby high-frequency tube and the additional low-frequency system at launch. The high-frequency source still acts on the native bulk and wall at every stage. The low-frequency mode carries its full phase and signed work from the start as a spectator. The preparation and binding of both systems, the full gravitational stress of the additional apparatus and the communication of charge between separated tubes would require a dynamical launch model.

Run `python -I carry.py --rebudget --output allocated.json --jobs 2`. The status and density-clock audit accompany the original shell and field quantities at the stopping event. A subsequent switch calculation should use those matched endpoint data and the transported source phase. [Fixed-total records](allocated.json)

# Finite-energy emitter on the outer tube

The collar is the short interval of bulk space between the emitting tube and the cosmological shell. Its fields propagate in both directions. On each of the two identical copies, the wave directed into the collar has characteristic amplitude $I$, and the wave returning to the tube has amplitude $O$. All energies below are per unit solid angle of the round three-sphere. The radial mesh, constraints, shell matter, remesh at shell time $t=0.08$ and formation brackets come from the [axial-energy launch solver](../../HDBLAST_AXIAL_ENERGY_ORIGIN_20261202/launch/).

## Boundary dynamics

The tube moves with proper time $\sigma$, areal radius $r$ and expansion rate $h=r'/r$. Primes denote derivatives with respect to $\sigma$. A single polarization mode has displacement $q=r^2P$, momentum $p=q'/r$, frequency $\omega$, and coupling $g$. Our boundary equations are

$$
q'=rp,\qquad p'=-\omega^2q/r+grE_{\rm drive},\qquad I=-gp/(2r).
$$

In the reciprocal calculation $E_{\rm drive}=E_{\rm far}=I+O$. The far side admits an outward traveling wave and supplies zero incident field. The matched-load control routes all of $O$ to a separate ideal absorber and takes $E_{\rm drive}=E_{\rm far}=I$. This is an intervention on the boundary condition. Geometry and fields within the collar and on the shell continue to evolve in both cases. The source and auxiliary load have no independent Einstein junction or gravitational stress in this calculation.

Every Runge–Kutta stage evaluates these equations with the current outermost cell's $r$, lapse, radial velocity and returning characteristic. The inherited solver advances shell proper time, so the source derivatives include its tube lapse $d\sigma/dt$. The source and the energy integrals survive radial remeshing. An additional step cap enforces $\max_i\omega_i\,(d\sigma/dt)\,\Delta t\leq0.05$ using the beginning-of-step lapse. The inherited radial Courant limit and narrow neutral-drive integrator also apply.

The kinetic and potential energies on one copy are $T=rp^2/2$ and $V=\omega^2q^2/(2r)$, with $U=T+V$. All energized single-mode runs start with $p=0$ and $q=\sqrt{2r_0U_0}/\omega$, using the initial constrained tube radius $r_0=1.99600499934$. We assign **each** copy $U_0=0.9780374424392836$, equal to the old total collar-directed energy of the two copies combined. The two new copies together therefore store $1.9560748848785672$. A symmetric, unforced, fixed-radius oscillator would send half its energy in each direction. We set $g=2\sqrt\omega$, the critical-damping coupling for the isolated constant-radius limit. The primary frequency choices are $\omega d=0.5,1,2$ for collar depth $d=0.002$. Geometry, returns and the oscillator determine the actual emission.

For the two-mode test, two polarization coordinates share the same radiating current. Each satisfies $q_i'=rp_i$, $p_i'=-\omega_i^2q_i/r+g_i r (I+O)$, with $I=-(g_1p_1+g_2p_2)/(2r)$. We use $\omega=\lambda(1,4)$ and $g=\sqrt\lambda(1.7113123309262084,3)$ with $\lambda=1511.7043847258083$. The two-mode preparation matches three unweighted moments of the benchmark pulse when the tube radius is frozen and the returning field is zero. The moments set the source before examining the shell outcome. Only $q_1$ starts displaced. The total initial energy per copy is $2r_0^3(0.0615)\simeq0.97811515$, giving the chosen isolated fluence $\int I^2 d\sigma=0.0615$. Source release begins at $\sigma=0$ in every run. [Isolated waveform calibration](../moments/)

## Energy and waveform checks

In the stored records, $C$ and $R$ are the cumulative two-copy sums of $2r^3 I^2$ and $2r^3 O^2$ integrated in $\sigma$. $F$ integrates $2r^3 E_{\rm far}^2$. The load energy $L$ is zero in reciprocal runs and equals $R$ in the matched-load control. Differentiating the oscillator Hamiltonian gives $U'=gr^2p E_{\rm drive}+h(T-V)$. The energy and signed-current checks are

$$
2(U-U_0)+C-R+F+L-W=0,\qquad W=2\int h(T-V)\,d\sigma,
$$

$$
M=\int r^2I\,d\sigma=-\tfrac12g(q-q_0).
$$

$C-R$ measures the net energy directed into the collar at its outer boundary. A wave can cross this boundary several times. In the two-mode case $T$ and $V$ sum the contributions of both oscillators, and $M=-\tfrac12\sum_i g_i(q_i-q_{i0})$. $M$ is a signed single-copy moment. The scalar and axial-field work budgets on the cosmological shell use that shell's own local measurements.

| Boundary at finest spatial mesh | Peak shell scalar | Shell stop time | $C$ | $R$ | $F$ | $L$ | $W$ | Final $U$ per copy |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Reciprocal, $\omega d=0.5$ | 0.00733506 | 0.195880 | 5.549803 | 5.529227 | 1.939609 | 0 | 0.004295 | 0.00009190 |
| Reciprocal, $\omega d=1$ | 0.00821200 | 0.239883 | 4.140239 | 4.073253 | 1.887221 | 0 | −0.000317 | 0.00077506 |
| Reciprocal, $\omega d=2$ | 0.00926817 | 0.438820 | 1.782843 | 1.117407 | 1.290483 | 0 | 0.000161 | 0.00015812 |
| Matched load, $\omega d=1$ | 0.00819895 | 0.597490 | 0.978091 | 0.551230 | 0.978091 | 0.551230 | 0.000107 | $<10^{-249}$ |

All four single-mode boundaries hit the prescribed lower shell radius $a<1.6$ before the scalar reached the neutral drive at $0.03$. The inherited prescribed-pulse control reached first positive daughter rest between shell times $6.2516250523$ and $6.2516383856$. The empty initially quiescent emitter produced zero flux and zero daughter rest. The matched-load test brings the gross inward energy within 0.0055% of the prescribed pulse and still misses the neutral drive throughout this interval. Each conclusion applies to its own live background, these chosen source laws and the modeled time interval.

## From the two-mode test to the neutral drive

The scalar crosses the neutral drive at $\phi=0.03$. During this short interval the shell's changing potential excites its own initially unexcited neutral oscillator. The solver resolves that drive, measures the neutral oscillator's action $a^3\rho_\chi/m_\chi$, then hands that value to the parent averaged description. The next table covers the two-mode emitter runs. The fluence-calibrated two-mode case starts with about 0.00795% more reservoir energy than the one-mode cases. A separate control on the doubled mesh sets its initial reservoir energy exactly to the single-mode value, $U_0=0.9780374424392836$, using the same frequencies and couplings. In the rows stopping at $a<1.6$, the scalar still increases at the cutoff. The reported maximum is taken over the completed interval.

| Radial mesh | Time reaching neutral drive | Neutral action at handover | Highest scalar reached | Stop condition | Shell stop time |
|---|---:|---:|---:|---|---:|
| Nominal | 0.25454962 | $3.317728\times10^{-16}$ | 0.36159019 | $a>120$ | 13.25115 |
| Doubled | 0.25453243 | $3.316208\times10^{-16}$ | 0.30681869 | $a<1.6$ | 2.48137 |
| Doubled, exact single-mode $U_0$ | 0.25481608 | $3.317785\times10^{-16}$ | 0.30607554 | $a<1.6$ | 2.47912 |
| Quadrupled | 0.25453175 | $3.316184\times10^{-16}$ | 0.29946503 | $a<1.6$ | 2.42956 |
| Quadrupled, half Courant step | 0.25453175 | $3.316184\times10^{-16}$ | 0.29946477 | $a<1.6$ | 2.42956 |
| Eightfold | 0.25453166 | $3.316183\times10^{-16}$ | 0.29940479 | $a<1.6$ | 2.42913 |

The nominal mesh reaches the scalar preparation point $0.36$. The three finer radial meshes contract through the stopping radius earlier. At quadrupled resolution the gross inward, returned and far-side energies were 1.469673, 0.565547 and 1.052061 at its cutoff. At eightfold resolution the scalar was still increasing at $d\phi/dt=0.154764$. Halving the Courant step at fixed quadrupled resolution changes the maximum sampled by $2.54\times10^{-7}$. Refining spatially from fourfold to eightfold at the same radial time step changes it by $6.00\times10^{-5}$. Every tested two-mode case produced a positive neutral action. At the same starting energy and doubled resolution the single-mode runs remained below the neutral drive, while the two-mode emitter reached it. The two-mode model changes both the mode content and the source response. Charged daughter rest remained zero. The prescribed pulse gave neutral action $2.659821\times 10^{-16}$ and later crossed the charged threshold.

## Numerical checks

Across all energized meshes, peak source-ledger residual was below $8.0\times10^{-10}$ in proper-energy units at the solver's diagnostic times. The peak signed-moment residual was below $1.2\times10^{-14}$. Every source model has nominal, doubled and quadrupled radial runs, and the reciprocal $\omega d=1$ case also has a separate nominal-mesh run with half the nominal time step. The JSON file records the exact event brackets, final field values, integrated energies, geometric and accounting diagnostics, and stopping status for each of the 21 runs. [Numerical results](results.json)

## Running and inspecting the solver

From this directory in the checkout or archived research tree, Python, NumPy, SciPy and a C++17 compiler can rebuild the solver and regenerate the optional sampled histories.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I -B run.py \
  --jobs 2 --traces /tmp/hd-emitter-raw --output /tmp/hd-emitter-results.json
```

For a shorter run, add `--only nominal_w1 nominal_shielded nominal_prescribed`. Each NPZ records shell time `t`, tube time `sigma`, reconstructed tube `r`, `lapse`, `h`, oscillator `q,p,q2,p2`, tube `I,O`, cumulative two-copy `emitted,returned,transmitted,load,expansion`, single-copy `moment`, shell `a,phi,pi,D`, wall characteristics `wall_in,wall_out`, axial electric and magnetic fields `wall_e,wall_b` and shell coupling `K`. Scalars `omega,g,omega2,g2,U0` describe each run. The prescribed control uses the upstream waveform and has no source oscillator, so its far-field diagnostic has no reservoir interpretation. Histories record every accepted state through tube time 0.05, then accepted states at spacings of at least 0.0001 through 0.2 and at least 0.0005 thereafter, including the final state. The integrated fluxes use all RK stages. [Live solver builder](run.py) · [Source quantities](emitter.hpp)

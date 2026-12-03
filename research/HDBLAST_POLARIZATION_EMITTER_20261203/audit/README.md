# Can the recorded return wave account for the source current?

The 21 runs include 19 energized emitters, one empty emitter and one prescribed pulse. We reconstructed each physical emitter from its initial displacement, the measured tube radius and the measured returning field. This separates radiation from the initially stored energy from radiation that the returning wave drives. The two parts interfere, so their energies include a signed cross term. The reconstruction uses the recorded geometry and returns from the same run. An intervention that changes those histories requires another coupled evolution.

| Boundary on the finest grid | Initial-displacement term | Return-driven term | Cross term | Reconstructed gross inward energy | Native gross inward energy |
|---|---:|---:|---:|---:|---:|
| One mode, $\omega d=0.5$ | 0.978150 | 4.462152 | 0.109503 | 5.549805 | 5.549803 |
| One mode, $\omega d=1$ | 0.978091 | 3.104247 | 0.057813 | 4.140150 | 4.140239 |
| One mode, $\omega d=2$ | 0.978064 | 0.793924 | 0.010848 | 1.782836 | 1.782843 |
| Matched return load, $\omega d=1$ | 0.978091 | 0 | 0 | 0.978091 | 0.978091 |
| Two modes, shared radiating current | 0.978120 | 0.496589 | 0.000601 | 1.475311 | 1.469617 |

These are two-copy energies per unit three-sphere solid angle, integrated to each run's own endpoint. In the one-mode middle row, a returning wave drives most of the cumulative inward radiation. Controlling that return gives an independent check. Routing the return to an ideal absorber eliminates the return-driven term and leaves almost the same initial contribution. In the two-mode row, the source starts with slightly more energy as specified by the pulse calibration. A separate doubled-grid two-mode control starts at the exact one-mode energy of 0.9780374424392836 per copy. It sends 1.023398 inward through tube time 0.05 compared with 1.023466 for the usual two-mode initial energy on that grid. The reconstructed field in the equal-energy control agrees within 0.109% of peak over its full history. [Live source and shell runs](../live/README.md) · [Numerical audit](results.json)

## Matching, stored energy and displacement

For any number of polarizations indexed by $j$, the source variables obey, in tube proper time $\sigma$,

$$
 q_j'=r p_j,\qquad
 p_j'=-\omega_j^2 q_j/r+g_j r E,\qquad
 I=-\frac{1}{2r}\sum_j g_j p_j .
$$

Here $I$ travels into the collar. $O$ returns to the source from the collar. In the reciprocal model the field driving the emitter and leaving the far side is $E=I+O$. A matched-return load instead directs $O$ to the load and gives $E=I$. Particle creation on the wall is computed by the separate coupled solver.

Write $K=\sum_j r p_j^2/2$, $V=\sum_j \omega_j^2q_j^2/(2r)$, $U=K+V$ and $h=r'/r$. Direct differentiation on the two copies gives

$$
 (2U)'=2h(K-V)-4r^3I E,\qquad
 \int_0^\sigma r^2 I\,ds=-\frac12\sum_j g_j[q_j(\sigma)-q_j(0)] .
$$

The signed area therefore depends on the endpoints. In the finest middle-frequency reciprocal run it reaches 97.55% of the initial-displacement scale by the contraction stop. A cyclic reset would require the weighted displacement to return to its initial value. The tested emitter starts displaced.

The two-copy balance counts the collar emission $2r^3I^2$, the return $2r^3O^2$, the far flux $2r^3E^2$, the passive load and the geometry work $2h(K-V)$. For reciprocal coupling the source's electrical gain has the exact upper bound

$$
 -4r^3I(I+O)=r^3O^2-4r^3(I+O/2)^2 \le r^3O^2 .
$$

At a given instant at most half the returning incident power can increase the stored energy electrically. Equality occurs at $I=-O/2$. For the matched load the source's electrical gain is $-4r^3I^2$ and the load receives all incident return power. A resonant wave can be reflected without being stored permanently.

## A one-mode flat-space reference

At constant radius, with $O=0$, resting initial displacement $q_0$ and critical coupling $g=2\sqrt\omega$, write $u=\omega\sigma$. The solution has $q=q_0(1+u)e^{-u}$ and $I=g\omega q_0 u e^{-u}/(2r^2)$. The energy fraction emitted through either face relative to that face's total is

$$
 1-e^{-2u}(1+2u+2u^2).
$$

Five to ninety-five percent is emitted between $u=0.408846$ and $3.147897$. The energy centroid is $1.5/\omega$ and the standard deviation is $\sqrt3/(2\omega)$. The initial state, constant radius, zero incoming field and full tail are part of this calculation. [Pulse-moment calculations](../moments/)

To isolate the frequency response, use energy coordinates $X=\omega q/\sqrt r$, $Y=\sqrt r\,p$ and flux amplitudes $i=r^{3/2}I$, $o=r^{3/2}O$. Then

$$
 X'=\omega Y-hX/2,\qquad
 Y'=-\omega X-\gamma Y+hY/2+g o,\qquad i=-gY/2,
 \qquad \gamma=g^2/2 .
$$

For the return-driven component at $h=0$ with zero initial state, the Laplace transfer functions are $R(s)=i/o=-\gamma s/(s^2+\gamma s+\omega^2)$ and $T(s)=1+R(s)$. At every real frequency $\nu$, $|R(i\nu)|^2+|T(i\nu)|^2=1$. Resonant incidence gives total reflection in this fixed-radius system. Passing each measured, flux-weighted return through this stationary filter gives reflected fractions of **80.6%, 76.2%, and 71.1%** on the finest grids in order of increasing frequency. Here the diagnostic incident field is set to zero beyond the last sample and the reflected energy includes the ensuing free decay. The actual return and geometry beyond the live stopping point are unknown.

At critical damping the stationary transition matrix has norm at most $e^{-\omega t}(1+2\omega t)$. Variation of constants therefore bounds the difference from the moving-radius solution, for equal initial energy coordinates and equal $o$, by $3\sup |h|\sqrt{2U}/(2\omega)$. The JSON reports both the computed difference and the bound evaluated with the sampled maximum. Sampling does not certify the continuum supremum.

## A transparency frequency between two resonances

On a fixed tube a weak harmonic return drives each oscillator through the same field $i+o$. Eliminating the momenta from their linear equations gives the admittance and the two scattering amplitudes

$$
 Y(s)=\frac12\sum_j\frac{g_j^2 s}{s^2+\omega_j^2},\qquad
 R=-Y/(1+Y),\qquad T=1/(1+Y).
$$

For two distinct frequencies with nonzero coupling, $R=-1$ at both bare resonances. Between them, the two induced currents have opposite phases and cancel at

$$
 \nu_0^2=\frac{g_1^2\omega_2^2+g_2^2\omega_1^2}{g_1^2+g_2^2}.
$$

At that frequency $R=0$ and $T=1$. The calibrated source predicts $\nu_0=2.16394368\,\omega_1$, or $3271.24315$ in the run's inverse tube-time units. A direct four-state complex-amplitude solve checks both resonances, the transparency and the off-resonance power balance. This would give a driven, stationary-tube simulation a separate observable for testing the assumed shared current. The evolving collar has broadband returns and a varying radius.

## Verification

The native code integrates all fields and the energy ledgers together. A Python implementation reads the recorded $r,O$, reconstructs the source and compares with its recorded $q,p,I$. For a critically damped mode it applies the analytic Green function at the midpoint radius. For the two-mode source it uses four states, the full cross damping matrix $g_j g_k/2$, a matrix exponential, and eight-point Gauss–Legendre integration of the interpolated forcing. Both replays use cubic interpolation of $O$, split each sample interval in half and retain its two endpoints. A second reconstruction drops every other input sample. Independent trapezoidal integration checks the reported cumulative fluxes, signed area and geometry work.

On a smooth prescribed variable-radius history both propagators converge at second order against SciPy's adaptive DOP853 solver. With 100, 200 and 400 intervals, the coupled-state errors scaled to the initial energy norm are $2.13\times10^{-4}$, $5.35\times10^{-5}$ and $1.34\times10^{-5}$. For the live one-mode models the maximum field disagreement is less than 0.0068% of peak. For the coupled two-mode model it is 0.073%, 0.088%, 0.109% and 0.122% or less at nominal, doubled, quadrupled and eightfold spatial resolution. The quadrupled grid with its time step separately halved gives a field error below 0.097%. The late samples have similar time spacing on each mesh, and the coupled two-mode endpoint changes with mesh. The finest two-mode fluence reconstruction differs from the native integral by 0.388% or less. For every energized run, the independently reconstructed and native *cumulative inward energies* agree at the common early cutoff $\sigma=0.05$ to within $1.31\times10^{-8}$ relative. The eightfold two-mode row there has 0.978120 from initial motion, 0.044744 from returns and a 0.000601 cross term, with 1.023466 recorded in total. The output includes per-run error measures and both signed and positive electric energy gains. [Source reconstruction](check.py) · [Full results](results.json)

Run from the study directory after saving the live trace files.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I -B audit/check.py \
  --live live/results.json --traces /tmp/hd-emitter-raw --output /tmp/hd-emitter-audit.json
```

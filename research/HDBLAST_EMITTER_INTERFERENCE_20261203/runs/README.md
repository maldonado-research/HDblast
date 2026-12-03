# The shell's response to a change in source preparation

The emitter consists of two coupled polarization modes on each of two identical outer tubes. The shell, bulk fields, initial geometry, frequencies, couplings and total source energy per tube come from the preceding simulation. Each mode starts with zero momentum. The variable tested here is how the stored energy is divided between the two initial displacements and which direction each mode initially points. The emitted field and the field returning from the bulk continue to act on the same source through the original equations. [Source model](../../HDBLAST_POLARIZATION_EMITTER_20261203/live/) · [Continuation equations](../../HDBLAST_CONTRACTING_CONTINUATION_20261203/live/)

For tube radius $r$ and source energy $U$, set $\omega_1 Q_1=\sqrt{2rU}\,c_1$ and $\omega_2 Q_2=\sqrt{2rU}\,c_2$, with $c_1^2+c_2^2=1$. Each sign pair shares both individual mode energies. The incoming field starts at zero in every case. Its shape and signed integral can change as the source moves. The flux of energy leaving and returning to the tube, radiation escaping its far side, change of oscillator energy and work done by the moving tube appear in the same energy balance as in the parent calculation. The signed-field integral uses both mode displacements measured from their respective initial values. Every run checks the initial energies and the integrated displacement identity. [Registered preparations](registration.md) · [Independent fixed-radius predictions](../prediction/)

## Five preparations

| Initially resting source | Radial grid | Largest shell field | First recorded stopping event | Shell time |
| --- | --- | ---: | --- | ---: |
| Original | 8× | 0.36164944 | Return to the neutral drive | 4.51894 |
| Same isolated signed area as original, reflected plus | 8× | 0.00835534 | First marginal sphere in the collar | 0.151543 |
| Same modal energies as reflected plus, reflected minus | 8× | 0.00776288 | First marginal sphere in the collar | 0.077744 |
| Maximum isolated signed area, maximum plus | 4× | 0.00970448 | First marginal sphere in the collar | 0.564967 |
| Same modal energies as maximum plus, maximum minus | 4× | 0.00949356 | First marginal sphere in the collar | 0.405037 |

The original preparation crossed the first potential barrier at field value 0.012. The four changed preparations turned before 0.012 on all their tested grids. None of those runs even entered the neutral drive at 0.03. For the equal-area positive preparation, doubling the fourfold resolution shifts the peak field by less than $2\times10^{-9}$. The original state reproduces the previous stop on each of its three grids, including its nonzero neutral action at re-entry. [Full run data](results.json) · [First-ascent work](../response/)

Across the thirteen registered histories the largest absolute source-energy residual is $6.4\times10^{-9}$ and the largest wall Friedmann-constraint residual is $1.2\times10^{-10}$ in model units, both rounded upward. The source displacement identity closes to within $5.3\times10^{-15}$. These residuals measure internal agreement in the discretized model.

The earliest marginality is bracketed by a sign change of the minimum sampled norm $F=r_x^2-u^2$, with $u=r_t/N$. The two reported null expansions at the radial node attaining the minimum are $3(u+r_x)/r$ and $3(u-r_x)/r$. One goes from positive to negative and the other remains negative in the sampled steps. The minimizing node is in the collar interior for the positive reflected preparation, at the shell endpoint for the negative reflected preparation, and at the outer tube endpoint for both maximizing preparations. Values at the endpoints use derivatives on the evolved side. These quantities locate the first sign change on the radial grid within the modeled collar. A claim about an event horizon would require a global spacetime. [Earlier geometry derivation](../../HDBLAST_CONTRACTING_CONTINUATION_20261203/validity/)

## Angles selected by the first ascent

The first-ascent survey selected three angles before their subsequent motion was inspected. All three excited neutral matter on both finer grids. The outcomes below use the eightfold radial grid. All runs retained exactly zero charged daughter rest.

| Source angle (radians) | Least shell radius | Largest scalar field | Terminal radius | Terminal scalar field | Stopping event |
| ---: | ---: | ---: | ---: | ---: | --- |
| −0.0818836 | 1.14272 | 0.189885 | 1.14272 | 0.189885 | First marginal sphere during contraction |
| +0.0964048 | 1.77196 | 0.345213 | 120.00004 | 0.345213 | Upper radius reached during expansion |
| +0.0145212 | 1.73708 | 0.361556 | 120.00001 | 0.256499 | Upper radius reached during expansion |

The smaller positive tilt briefly reached the change in electromagnetic coupling, where the scalar reversed direction. Its shell kept expanding. The larger positive tilt approached that change from below. At the chosen terminal radius each shell was about 68–69 times its minimum radius. The two finer grids give the same three qualitative outcomes. Between the fourfold and eightfold grids the endpoint scalar fields differ by less than 0.000031 for both expanding cases. A future-excursion bound tests whether either can escape the constant-potential region if the five-dimensional solution continues regularly in the same positive-mass sector. [Early angular brackets](../angles/) · [Full holdout data](holdout.json) · [Expansion and field limits](plateau.md)

## Reproduction

Run from this directory in the repository or standalone archive. These commands rebuild the C++ solver and write machine-readable results. Optional compressed histories include the signed source and shell fields on a common native time axis and are used by the accompanying independent diagnostics. Use at least Python 3.12, NumPy and a C++17 compiler.

```sh
OPENBLAS_NUM_THREADS=1 python -IB run.py --jobs 2 --traces /tmp/emitter-traces --output /tmp/emitter-runs.json
OPENBLAS_NUM_THREADS=1 python -IB holdout.py --angles ../angles/results.json --jobs 2 --traces /tmp/emitter-traces --output /tmp/emitter-holdout.json
```

`events` retains the accepted left and right shell states bracketing each event. Field threshold events, neutral initiation and first daughter formation are separate entries. Where marginality is encountered, `guard_geometry` records the minimizing radial state on both sides of the time bracket. The original case terminates at the first return to the drive after the parent's neutral oscillation was averaged. The historical calculation resolved that return separately. [Previous phase calculation](../../HDBLAST_CONTRACTING_CONTINUATION_20261203/phase/)

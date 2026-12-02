# Independent audit of the incoming pulse

The emitting tube has proper clock $\sigma$ and areal radius $r(\sigma)$. The integrated incident energy used by the coupled solver, in its reduced angular convention, is

$$E=2\int r(\sigma)^3 I(\sigma)^2\,d\sigma.$$

Here $I$ is the signed incident characteristic at the tube. To check the source independently, the audit reconstructs $I$ from its closed-form profile and recomputes its normalization with adaptive quadrature. It checks the field at every saved source-clock knot. It then integrates the reconstructed field with eight Gaussian nodes per interval and linear interpolation of the recorded tube radius. Repeating that calculation after dropping every other radius knot measures the dependence on the interpolation. The flux-weighted centroid and standard deviation report when the tube emitted energy and over what time scale.

For the duration scan let $I=\sqrt{d/w}\,b((\sigma-\sigma_0)/w)/N$, with $N^2=2\int b^2 ds$. Independently of the radius, $2\int I^2d\sigma=d$ and $\int I d\sigma=\sqrt{d w}\int b\,ds/N$. The latter changes when the width changes, even if the emitted energy is held fixed. The RMS angular frequency of the two-sided power spectrum of the prescribed field is $w^{-1}\sqrt{\int |b'(s)|^2ds/\int |b(s)|^2ds}$ by Parseval’s identity. A duration change therefore also changes the bandwidth in the emitter’s proper time. The calculation uses the derivative of the analytic taper and the carrier. These quantities measure the prescribed incident field. A separate evolution is required to determine how much energy reaches the wall and what it produces.

As a check on the separate time-reversal calculation, take a stationary source radius. The energy centroid of the original pulse lies at phase 2.74919563. Exact time reversal puts it at 1.22919478. The positive delay that restores the original centroid is therefore $1.52000084w$, or 0.00152000084 at the reference width. The moving-tube experiment calibrates the delay against the evolved radius. [Time-reversal and delay tests](../shape/)

Across all 48 pulses, the reconstructed field agrees with the saved field to within $6.27\times10^{-16}$ of peak amplitude. The reconstructed energy agrees with the native ledger to within $2.77\times10^{-10}$ relative. Using every other radius knot changes the reconstructed energy by at most $8.29\times10^{-10}$ relative. For the 12 centroid-matched duration controls, the independently integrated centroids match their registered reference to within $6.85\times10^{-14}$ of the pulse’s support duration.

Each machine-readable row corresponds to one finite-resolution coupled history. The relative reconstruction error compares the quadrature with the solver’s accumulated source-energy ledger. The density and clock used for these moments are local to the emitting tube. [Audit code](check.py) · [Results](results.json)

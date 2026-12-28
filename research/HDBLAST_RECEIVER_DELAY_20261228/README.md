# Can a passive receiver hide the origin of a pulse?

Ricardo Maldonado · HDblast · 28 December 2026

[Illustrated report](delay.pdf) · [Interactive graph](https://maldonado-research.github.io/HDblast/arrival/#receiver-delay) · [Equations](model.md) · [Storage tests](reserve.md) · [Initial expansion](onset.md) · [Reproduce and inspect limits](checks.md)

The [previous archive](https://doi.org/10.5281/zenodo.25702407) compared two different emitters, A and B, at the same starting energy. Adjusting their initial orientation and reflection strength brought two normalized radiation measurements into close agreement. A third comparison at receiver radius 3.75 still differed by about 0.106%. Can that difference identify the source if energy spends time in the receiving shell?

**The sign depends on what the receiver does with the wave.** Keeping each preparation fixed, a passive filter changes the phase of a returned wave while preserving the reflected power fraction for a steady sinusoid. The earlier positive difference becomes negative. Storing half the available power before releasing it into radiation gives a smaller positive difference.

| Receiver rule | A relative to B at 3.75 | A relative to B at 4 |
|---|---:|---:|
| Immediate | +0.10632% | −0.00006% |
| Half stored for later heating | +0.07186% | +0.03933% |
| Phase delay in wave response | −0.04673% | −0.01121% |
| Common simple release ceiling | below 0.000001% in magnitude | below 0.000001% in magnitude |
| Same ceiling, 1% bypass | −0.00086% | −0.00256% |
| Higher ceiling, supply falls short | +0.06670% | +0.20291% |

These are 320-cell inverse-radius simulations. Each entry is $100[(\rho_A(R)/\rho_A(3))/(\rho_B(R)/\rho_B(3))-1]$. Compare [all cases](summary.csv), [profiles](profiles.csv) and [energy budgets](balances.csv). All quantities use the model's units.

**Even absolute radiation density can agree.** When both shells store all available power and can meet a common prescribed rate of release, their radiation histories as functions of radius agree exactly in the equations. This holds for a simple example with one scale. We also designed a more flexible law from B's immediate response. Both preparations can follow that particular curve in the simulations. Halving the maximum release rate per unit stored energy breaks the fit before radius 3. This is an intentionally tailored counterexample. It supplies no evidence for such a material in nature.

**Expansion retains information in this pair.** Radiation, stored energy and normal pressure enter different equations. For regular launches with the stipulated reflection amplitudes, the first nonzero term in the expansion deficit has different coefficients for A and B, independently of the finite storage rates. The implied difference is only about $6.5\times10^{-13}$ at receiver age 0.001 to leading order. With the fitted law the simulated expansion rates differ by about 0.00166% at radius 3.75. Neither result guarantees that a measurement could distinguish them.

The calculation follows a prepared scalar pulse between two gravitating shells in five dimensions. It assigns some energy to a fluid with radiation pressure. It does not derive a thermal plasma, an origin for the pulse, a Big Bang or an astronomical signal. The next test should constrain the receiver response from microscopic dynamics and test whether the joint measurement below is possible with a physically derived source.

**If reflection is also free**, the [joint test](onset.md#can-a-different-reflection-amplitude-hide-the-expansion-difference) uses both the initial expansion and the total energy density gained, including hidden storage. Adjusting reflection can cancel one cubic difference. It cannot cancel both for this calibration. The size of that obstruction is sensitive to the spline used for the source, and the hidden energy would need an independent measurement.

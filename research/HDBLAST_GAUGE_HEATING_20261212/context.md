# What carries over from the literature?

## A brane calculation with the same temperature dependence

Yeasmin and Deshamukhya, [*Warm inflation in a braneworld scenario*](https://doi.org/10.1140/epjc/s10052-026-16156-3), write a coefficient proportional to the cube of the temperature divided by the square of a field scale in [preprint Eq. 38](https://arxiv.org/abs/2512.09389). They consider the dynamics of natural inflation on a brane with a radiation bath. Here the field starts on a contracting closed shell, travels up a different potential and can lose energy to the bulk. We solve for the turn directly. We do not use an expanding slow-roll solution at zero expansion rate.

Berghaus, Graham and Kaplan, [*Minimal Warm Inflation*, Eq. 23](https://arxiv.org/html/1910.07525#S2.E23), motivate a friction coefficient given by the diffusion rate of gauge topology divided by twice the temperature and the square of the coupling scale. [The field-range calculation](field_range.md) uses that normalization. The factor of two is absorbed into our dimensionless coefficient $\kappa$. In particular $\kappa$ is an assumed transport parameter. It is not the gauge coupling. [Guin and Sharma](https://arxiv.org/abs/2604.07256) study thermal and nonthermal soft gauge fields with lattice methods. Their rate would need matching to a specified gauge theory and state before it could replace this constant.

## From vacuum to heat

[DeRocco, Graham and Kalia](https://arxiv.org/abs/2107.07517) and [Fujita, Mukaida and Tsuji](https://arxiv.org/html/2503.01228#S3.SS2) motivate distinguishing the growth of gauge waves from their thermalization. We adapted the linear wave equation to the discrete spectrum of a closed shell. Our [one-mode bound](vacuum.md) tests whether the field could drive that growth while ignoring the cost. A coupling turned on only at the cut avoids that test but introduces a separate preparation problem.

The fastest unscreened physical wave number in the continuum approximation is $p_* = \alpha |d\Phi/d\tau|/(4\pi f)$. The small-bias requirement $|d\Phi/d\tau|/(fT)\le0.1$ then requires $T\ge4\pi p_*/(0.1\alpha)$ at the same speed. For $\alpha=0.05$ this is more than 2,500 times $p_*$. A wave reaching nonlinear amplitude at one scale does not by itself demonstrate such a temperature. Feedback that slows the field would lower this requirement.

## Two assumptions that need their own models

[Agrawal, Fan and Reece](https://arxiv.org/abs/1806.09621) discuss the mismatch between an axion field range and a much smaller coupling scale. The winding count in this study is a necessary ratio in one compact realization. Any proposed construction must give the period of a gauge-invariant physical field, the anomaly coefficient, the effective cutoff and the potential over the excursion. Assigning a large integer alone establishes none of them.

[Drewes and Zell](https://arxiv.org/abs/2312.13739) examine how fermions modify heating. [Mojahed](https://arxiv.org/abs/2611.31600) analyzes the limits of a linear friction law in the Standard Model, including chemical potentials. These motivate keeping an idealized pure gauge gas separate from visible matter. A realistic coupling to the Standard Model would require additional dynamical charges, relaxation rates and a check of the approximation at the actual bias. The 2026 arXiv studies here are treated as preprints.

## Connections within the research program

The [Unified Theory of Everything direct-drive calculation](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7377d2ee166741770a973c25098d5c14d5720b13/checkpoint_2026_12_12/drive/MODEL.md) illustrates a source with retained incident power. Its [compression test](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7377d2ee166741770a973c25098d5c14d5720b13/checkpoint_2026_12_12/compression/RESPONSE.md) and the [HDblast response study](https://doi.org/10.5281/zenodo.25130128) motivate accounting separately for heat, temporary storage and loss. The present receiver already reflects part of its incident power. Adding a second full copy of that power as heat would double count it. The seed here comes out of the kinetic energy remaining on the receiving shell.

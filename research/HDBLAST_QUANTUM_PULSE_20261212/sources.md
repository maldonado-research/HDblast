# How this study uses earlier work

This is a targeted literature check through 12 December 2026. The exact Sauter spectrum and feedback of a charged current on an electric field are established subjects. Our contributions here are the specific energy comparisons, bounds, crossing test and numerical experiments for the HDblast reference inputs. We have not established priority for the inequalities in the wider literature.

## Prescribed fields and particle counts

- [Taya, Fujii and Itakura, *Finite pulse effects on electron–positron pair creation*, §3](https://arxiv.org/abs/1405.6182) give the finite Sauter-pulse spectrum and discuss the limits of perturbative and nonperturbative descriptions. We use the spin-resolved in/out probability. [The derivation](bound.md) fixes the sign of the kinetic momentum and the two spin states in the energy integral.
- [Aleksandrov, Plunien and Shabaev, §II.3](https://arxiv.org/abs/1811.01419) compare the locally constant approximation with the exact temporal Sauter answer. Our [numerical comparison](spectrum.py) also weights both occupations by the final pair energy. Efficient acceleration can make the energy comparison different from a particle count.
- [Space-time dependent correlations in electron-positron pair creation, especially Fig. 2](https://arxiv.org/abs/2612.16853) uses an equal-time density correlation function for a Sauter pulse. A correlation test could probe charge separation in a future spatial calculation. Our integrated energy does not determine those correlations.

## Currents and feedback

- [Beltrán-Palau, Navarro-Salas and Pla](https://arxiv.org/abs/2001.08710) treat adiabatic regularization for a Dirac field in time-varying electric backgrounds. Removing the instantaneous filled-sea energy in a finite band leaves a cutoff-dependent response. A continuum calculation needs a consistent current and stress tensor subtraction and a specified physical charge.
- [Jiang et al.](https://arxiv.org/abs/2301.04026) study the feedback of produced pairs and plasma oscillations in rapidly oscillating electric fields. [Gralla and Mizuno](https://arxiv.org/abs/2511.23464) study massive QED in one spatial dimension. Those settings illustrate why the field should be evolved. Neither sets a reversal time or the particle content of a three-dimensional shell.
- [Abdukerim](https://arxiv.org/abs/2611.02899) studies superposed pulses with different spatial widths in one spatial dimension. Our [switching test](window.md) varies the temporal envelope at fixed peak and impulse. A spatial test would require additional degrees of freedom.

[Earlier studies by the same author](related.md) supply two-state evolution and work checks. [Cloud 5](https://doi.org/10.5281/zenodo.25134675) supplies the reference scale, prescribed loss range and shell trajectories. Its local pair-creation rule is a separate assumption. No source cited here establishes it on the evolving shell.

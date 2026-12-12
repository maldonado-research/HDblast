# What related projects can contribute to the first-particle test

These public calculations suggest consistency checks. They supply no independent evidence of gauge particles, a hot bath, or expansion in HDblast.

## Separate a current's stored energy from dissipation

The [driven-shell model](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7377d2ee166741770a973c25098d5c14d5720b13/checkpoint_2026_12_12/drive/MODEL.md) explicitly subtracts stored response energy before computing bath production. Its assumed full retention differs from HDblast, which receives $j^2-(j-bu)^2$. The [transfer test](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7377d2ee166741770a973c25098d5c14d5720b13/checkpoint_2026_12_12/compression/TRANSFER.md) shows why matching only total density can miss a change of pressure or scalar force.

One application to the Cloud 5 drain is to replace the instantaneous conformal current $\nu Y$ by $J$ with $\tau J'+J=\nu Y$. Keep $\nu,\tau>0$ constant and subtract $J$ in the equation for $Y'$. The exact split for this trial law is

$$
U=\frac{\tau |J|^2}{2\nu},\qquad D'=\frac{|J|^2}{\nu},\qquad
(E_{\rm wave}+U+D)'=BA\,X\cdot Y .
$$

The current stores $U$ and releases $D$. A changing $\tau/\nu$ adds $(\tau/\nu)'|J|^2/2$ to the right side and requires an additional energy account. Even for constant coefficients, the material pressure and origin of the carriers require a model. The [material-current test](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7377d2ee166741770a973c25098d5c14d5720b13/checkpoint_2026_12_12/material/CURRENT.md) illustrates why the sign of the kinetic energy for transverse motions matters.

A local check with constant $A$ and $BA>n$ gives the positive growth exponent from

$$
s^2+\frac{\nu s}{1+\tau s}=n(BA-n).
$$

The left side increases strictly with $s>0$ and decreases with $\tau$ at fixed $s$. Increasing the response time at fixed zero-frequency conductivity therefore increases the growth rate of this unstable mode. This prediction is for a frozen drive. The changing launch and subsequent reversal still require a coupled evolution. The [finite-response study](response.md) evaluates this diagnostic on both launches.

## Controls for a future kinetic calculation

- [AntiMatter charge and source matching](https://github.com/maldonado-research/AntiMatter/blob/69c01f5e3fb6567933383cbaca8b1760371c34d8/research/rounds/2026-10-02_sm_operator_gate/README.md) separates a conserved charge, symmetric pair creation and a net asymmetry. Track the charge constraint and the carrier energy independently. Check relaxation against the drive's variation before assigning equilibrium susceptibilities. The quoted electroweak coefficients depend on a different plasma.
- [DMDE source tests](https://github.com/maldonado-research/dmde-research/blob/34c6347fab1018f9e4bd707c5270270bbabe5ba6/research/rounds/2026-10-02-source-adapter-preflight/README.md) compare the actual source against a zero source at identical states. A moving endpoint there caused nonmonotonic grid error. Test the current immediately before, at and after a switch, vary its position relative to the time grid, and verify integrated work separately from event times.
- [The Einstein Audit's threshold measures](https://github.com/maldonado-research/faster-than-light/blob/65c0e6b0ac60f20e43e3992584d73d27d77b13c3/docs/CORE_MATHEMATICS.md) separate occurrence from magnitude. For HDblast compare the time above a chosen energy threshold and the integrated excess there. Neither statistic gives the odds of the hypothesis. No assumption about faster-than-light propagation enters.
- [The horizon-response validation draft](https://github.com/maldonado-research/black-holes-hrf/blob/04436742ebc8c20f7e3ff201f1d9c98e8761a25f/release/v5.3/NEXT_ANALYSIS_PROTOCOL_DRAFT.md) distinguishes detecting an effect from attributing its cause. Fix the response law and thresholds before checking fresh pulse shapes. The two familiar launches are controls. Successful fits to them could still reflect the choice of current or conversion time.

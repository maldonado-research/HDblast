# Loading a field, retaining its energy and producing radiation

## What a pulse can do

Gen, Ishibashi and Tanaka considered a bubble nucleated in a five-dimensional false vacuum. Its collision with a brane ends an existing inflationary phase and transfers kinetic energy to the brane. Their model is an early precedent for a bulk event heating a brane. Here the receiver starts empty and contracts before illumination. Its matter must first acquire and retain enough negative pressure to reverse that motion. [Brane Big-Bang Brought by Bulk Bubble](https://arxiv.org/abs/hep-th/0110286)

Classical excitation over a potential barrier is a known possibility. In the relativistic bubble collisions studied by Giblin and colleagues, a temporary superposition of two field profiles gives a calculable displacement. Reaching the desired minimum depends on that displacement and on subsequent field evolution. The HDblast incident power alone specifies neither a signed scalar force nor the field displacement. A proposed interaction must debit the power it uses and specify how the field slows near its destination. [Giblin et al., free passage and its corrections](https://arxiv.org/abs/1005.3493) · [Johnson and Yang, gravitational junctions](https://arxiv.org/abs/1005.3506)

## Where the force and heating terms come from

For a cold population with conserved number density per comoving volume, the physical number density $n$ satisfies $\dot n=-3Hn$. A field-dependent rest mass gives $\rho_d=n m(\phi)$ and

$$
\dot\rho_d+3H\rho_d=n m_{,\phi}\dot\phi .
$$

The scalar equation therefore includes the force $-n m_{,\phi}$. Injection of particles adds the term $m(\dot n+3Hn)$ to the dust energy balance. This distinguishes incoming energy from work done by changing the mass. Zhang’s exponential mass example has this sign and normalization. Brax and colleagues give a related matter-dependent effective potential. The mass function and the preparation of cold particles on this shell remain model choices. [Zhang, Eqs. 5–8](https://arxiv.org/abs/astro-ph/0503075) · [Brax et al., Eq. 5](https://arxiv.org/abs/astro-ph/0408415)

With nonzero momenta, the force is proportional to $\rho_d-3p_d$. For particles sharing the same magnitude of comoving momentum $k$, the ratio $(\rho_d-3p_d)/\rho_d=1/[1+(k/(am))^2]$ falls as the mass drops at fixed radius. Brookfield and colleagues derive the corresponding background equations for a collisionless distribution of particles with varying mass. This relation supplies a check on the finite-momentum control, independent of the identity of the particles. [Brookfield et al., Eqs. 7–11](https://arxiv.org/abs/astro-ph/0512367)

An exactly homogeneous canonical field at rest in a positive local minimum has pressure equal to minus its energy density. A friction term $\Upsilon\dot\phi$ transfers energy at a rate $\Upsilon\dot\phi^2$, which vanishes at rest. Retaining the earlier fluid law $Q=\Gamma V$ at that minimum would require an additional interaction. Even while the field moves, a local friction law needs justification. A thermal derivation may require a bath whose relaxation time is short compared with the field variation and expansion times. [Bastero-Gil et al., Eq. 2](https://arxiv.org/abs/1604.08838) · [Montefalcone et al., Eqs. 2–3](https://arxiv.org/abs/2306.16190) · [Bartrum, Berera and Rosa](https://arxiv.org/abs/1412.5489) · [Ai et al., condensate damping](https://arxiv.org/abs/2108.00254)

A tunneling interpretation raises a different test. The nucleation rate per spacetime volume and the decay rate per unit proper time have different dimensions. For a homogeneous background with false-vacuum survival probability $P=\exp(-I)$, the expected physical volume remaining in that phase scales as $a^3P$. It shrinks only where $\dot I>3H$. Inferring an effective release history would require the nucleation rate, bubble growth, overlap and spatial geometry. This volume test alone does not demonstrate completion or justify the assumed homogeneous rate. [Ellis, Lewicki and No, Eqs. 2.25–2.26](https://arxiv.org/abs/1809.08242)

## What a radiation equation of state measures

Yamada’s December 2026 preprint treats the nonthermal products of bubble collisions and a relativistic bath separately. In Eqs. 2.30–2.31 both redshift as radiation. The transfer rate between them cancels when their energy equations are added. Thus the same expansion history can accompany very different thermal fractions. An HDblast prediction of temperature would require scattering and energy redistribution in a specified particle sector. The paper’s bubble spectrum and particle interactions pertain to its own model. [Yamada, Thermalization after Runaway Phase Transitions](https://arxiv.org/abs/2612.02563)

## Earlier project checks

The December 4 calculation placed a new field in a pre-existing metastable state at radius 120. Its friction transferred energy to a massless fluid during the subsequent descent. The December 10 calculation started from an empty shell and prescribed the partition of absorbed power and the rate of its later release. The difference between these initial states makes loading a separate physical requirement. [Preloaded field and coupling](https://github.com/maldonado-research/HDblast/blob/71be2a9212ba8e768ce116c7927e2b8a8465d7f1/research/HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/transition/README.md) · [Empty receiver and fluid conversion](https://doi.org/10.5281/zenodo.25061640)

### Could the December 4 field load in the December 10 pulse?

Keep the two old barrier parameters $b=0.0002,0.0003$ and the old angular frequency $\omega_0=4$. Rescale the false minimum to the target density $V_0$ of each December 10 loading test. In canonical field units $\phi=F x$ the earlier quartic is

$$
U(x)=V_0\left[1+\frac{3x^4-4(1+b)x^3+6b x^2}{1-2b}\right],
\qquad F=\frac{\sqrt{12V_0 b/(1-2b)}}{\omega_0}.
$$

Starting in the empty minimum $x=1$ requires reaching the intervening barrier at $x=b$. Assume a continuous classical path, fixed potential, canonical kinetic energy, nonnegative other contributions and a total density bounded by the final density $e_T$ throughout loading. The last bound follows from contraction, the null energy condition and nonnegative input. Since $U$ is nonnegative from $1$ to $1/2$ and at least $U(1/2)$ from $1/2$ to $b$, even the fastest climb obeys

$$
T_{\rm climb}\ge F\left[\frac{1/2}{\sqrt{2e_T}}+
\frac{1/2-b}{\sqrt{2(e_T-U(1/2))}}\right].
$$

| Earlier loading test | $V_0$ | $e_T$ | Available time | Lower bound at $b=0.0002$ | Lower bound at $b=0.0003$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Compact | 0.08903951 | 0.11130120 | 0.00022251 | 0.009646 | 0.011814 |
| Calibrated | 0.01274778 | 0.01300805 | 0.00843271 | 0.011791 | 0.014441 |

Available times are rounded upward and lower bounds downward. Even the smaller barrier parameter needs over 43 times the compact interval and over 1.39 times the calibrated interval just to reach the barrier. This test concerns the particular rescaled quartic and the specified pulse windows. The old release calculation began with the field already loaded. [Old field parameters](https://github.com/maldonado-research/HDblast/blob/71be2a9212ba8e768ce116c7927e2b8a8465d7f1/research/HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/transition/README.md) · [Time and density inputs](https://github.com/maldonado-research/HDblast/blob/71be2a9212ba8e768ce116c7927e2b8a8465d7f1/research/HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/scalar/results.json)

### Related methods

Two earlier audits supply methodological checks. The time-dependent mass calculation in the TOE project gives an example where the stationary interaction coefficient cancels even though a changing mass can produce particles. The AntiMatter project keeps conversion efficiency explicit in the energy bound. For a driven HDblast field these checks motivate evolving the actual excitation and tracking where all the absorbed energy ends up. Each project uses its own matter model and normalization. [Time-dependent mass calculation](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/c284afaa99c9a1e1fbde92a5547892f0ff9a2ce4/checkpoint_2026_09_06/dynamic_eft_review.md) · [Efficiency-dependent energy budget](https://github.com/maldonado-research/AntiMatter/blob/69c01f5e3fb6567933383cbaca8b1760371c34d8/research/AM1231/v1.23.1/v1.23.1_efficiency_energy_frontier.md)

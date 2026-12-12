# Checks for a current with memory

These comparisons suggest ways to test a calculation. They supply no particle yield or evidence of a hot plasma.

## Check work and the current at specific times

In an earlier [retarded response calculation](https://github.com/maldonado-research/HDblast/blob/bf5af063e8d659b465c170840186c4758e77dc81/research/HDBLAST_CAUSAL_YUKAWA_ENERGY_20261119/memory/MEMORY.md), a cutoff of 80 recovered 99.92% of the work over a complete switch, yet the complex response at time 2.10 differed from the infinite-band answer by 0.426 in that model's units. In the [related material model](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/b4ce634ed80934342bfced03547c60ddd0e4110e/checkpoint_2026_12_12/compression/RESPONSE.md), subtracting the stored energy of three response variables isolates a nonnegative source. Neither model fixes the electric current here. Test both integrated work and the signed current at selected times. Energy in a responsive degree of freedom can still return to the wave.

## Keep the same modes when the field reverses

Use the [Cloud 7 patch convention](https://github.com/maldonado-research/HDblast/blob/bf5af063e8d659b465c170840186c4758e77dc81/research/HDBLAST_SHELL_CURRENT_20261212/patch.md) with kinetic comoving momentum $b=k+\mathcal A(s)$, canonical label $k$ and relative radius $\alpha$. Let $d(s,b)$ be the charged energy per unit $b$ in the patch's scaled units, summed over spin and a fixed transverse comoving range. For a **fixed kinetic window** $L\le b\le U$, changing the integration limits in canonical momentum gives

$$
D_{[L,U]}'=\mathcal A'J_{[L,U]}+\alpha'M_{[L,U]}
+\mathcal A'\big[d(s,L)-d(s,U)\big].
$$

Here $J$ and $M$ are the patch current and mass derivative on that same window. This follows by differentiating the integral between $L-\mathcal A$ and $U-\mathcal A$. The last term tracks energy crossing the two edges. The transport factor changes sign when the field reverses. Omitting modes that can later return loses their prior state. A fixed canonical window has no such edge term. A fixed **physical** momentum window would also move with $\alpha$. When $\mathcal A'$ vanishes, evolve in time or join monotone branches with the full state retained.

## Compare several readings with one preparation

An [earlier preparation test](https://github.com/maldonado-research/HDblast/blob/bf5af063e8d659b465c170840186c4758e77dc81/research/HDBLAST_QUANTUM_MEMORY_20261119/floor/FLOOR.md) showed that suppressing final emission could cost extra initial energy. For a prescribed trajectory, the [two-reading test](https://github.com/maldonado-research/HDblast/blob/bf5af063e8d659b465c170840186c4758e77dc81/research/HDBLAST_SHELL_CURRENT_20261212/endpoints.md) extends to any finite list of times. Write the energy of each mode at time $j$ as $\omega_j+h_j\cdot O_j R$ with the same initial vector $|R|\le1$ and rotation $O_j$. Take weights $\lambda_j\ge0$ summing to one and energy budgets $B_j$ in the same units. A common state that fits every reading requires

$$
\int\left[\sum_j\lambda_j\omega_j-
\left|\sum_j\lambda_j O_j^\mathsf T h_j\right|\right]d\Gamma
\le\sum_j\lambda_j B_j.
$$

Minimize the weighted sum over each unit ball by pointing $R$ opposite the weighted vector. The measure $d\Gamma$ must track the same mode labels at every reading. A violation for even one choice of weights excludes a common preparation. For a finite positive quadrature with independent unit balls, maximizing the left side minus the right side gives the least possible worst budget overrun by the minimax theorem for a function affine in each argument on compact convex sets. This comparison is conditional on state-independent rotations. It does not solve for the field after feedback or count energy produced.

## Public records

On 12 December 2026 the Zenodo [creator search](https://zenodo.org/api/records?q=metadata.creators.person_or_org.name%3A%22Maldonado%2C%20Ricardo%22&all_versions=true&size=25) returned 156 distinct versions over seven pages. The [ORCID search](https://zenodo.org/api/records?q=metadata.creators.person_or_org.identifiers.identifier%3A%220009-0009-3937-6527%22&all_versions=true&size=25) returned 146 over six pages, all in the creator set. Ten earlier versions omit the identifier and share a series with an identified record. Both searches returned the same nine latest records. [Cloud 7](https://doi.org/10.5281/zenodo.25136221) was the only addition since the previous inventory. This review covered public metadata and selected calculations.

## Which physics the literature supports

The search focused on time-dependent pair currents, the accuracy of local rates and anisotropy in early-universe models. It was a targeted review using Firecrawl, including recent preprints through 12 December 2026. These studies supply comparison problems. None is observational evidence for this shell or its assumed particle content.

* [Kinetic approach to the Schwinger effect during inflation](https://arxiv.org/abs/1909.10332), especially equations 20 and 22–25, connects the source energy moment to the polarization current. We charge the electric field for the transverse and rest energy of newly formed pairs and keep the later conduction work separate. [Earlier work on backreaction](https://arxiv.org/abs/hep-ph/0311293) already compares kinetic sources with quantum evolution. A current that screens a field and leads to oscillations is an established phenomenon.
* [Tests of the locally constant field approximation](https://arxiv.org/abs/2012.10751) concern production in prescribed fields. A good final count alone cannot test the current at earlier times. We compare [solvable pulses](benchmark.md) and [individual spinor passages](spin.md) separately from the work and pressure tests.
* [Effective treatment of U(1) gauge field and charged particles in axion inflation](https://arxiv.org/abs/2204.01180) uses an equilibrium treatment with conductivities. The sharp early rise here motivates retaining momentum history before assuming equilibrium. [A scalar study of self-consistent backreaction](https://arxiv.org/abs/2412.09436) highlights reversible oscillations in instantaneous occupations. Its field statistics differ from the two spin blocks here.
* [Massive QED in one spatial dimension](https://arxiv.org/abs/2511.23464) provides a recent example of plasma oscillations with backreaction. The dimensionality matters. A frequency from that system would omit our transverse distribution.
* [Nandi, November 2026](https://arxiv.org/abs/2611.41484), considers how kinetic mixing affects Schwinger dissipation in a dark-photon model using a steady-state conductivity approximation. This motivates checking the sensitivity to the charged sector. Our factors of two on the source are sensitivity tests only. A different charge also changes acceleration and the production exponent.
* [Anisotropic brane cosmology, revised November 2026](https://arxiv.org/abs/2602.08974), shows why shear can matter at a turning point. Its timelike extra dimension and background equations differ from ours. Our pressure calculation raises a concrete question about spatial averaging and shear. The local pressure difference cannot be inserted directly into that paper's bounce criterion.

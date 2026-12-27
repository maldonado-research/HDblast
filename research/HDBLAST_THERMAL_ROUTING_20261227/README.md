# Thermal beams with the same recoil

**Ricardo Maldonado · HDblast · 27 December 2026**

[Illustrated report](routing.pdf) · [Interactive phase comparison](https://maldonado-research.github.io/HDblast/arrival/#thermal-routing) · [Derivation](beam.md) · [Reproduce and see sources](checks.md) · [Previous study](../HDBLAST_RETURN_PATHS_20261227/README.md)

**How much can the outgoing wave tell us about the source of a hypothetical higher-dimensional pulse?** In this example even knowing the entire transmitted wave leaves an ambiguity. Turn a reciprocal filter around and the wave reaching the exterior stays the same at fixed input. The phase of the wave reflected back into the hot shell changes. So does the energy stored during scattering. Only one orientation can meet the shell's pressure constraint when all nonzero angular degrees participate.

## What changed

[Earlier work](../HDBLAST_RETURN_PATHS_20261227/launch.md) could follow a changing target by prescribing complex amplitudes for many independently controlled carriers. Here a single stationary thermal field drives each harmonic copy. Its random phases are unknown. A smooth frequency response at each degree concentrates power towards the normal. We allow the angular distribution to change while fixing the total power and outward normal force. This is a weaker target than reproducing the entire beam.

The [calculation](beam.md) freezes each age from 0.10001 through 0.52 separately. In this interval the source is at full power and has yet to steer. The model is a gravitating surface at fixed radius in five-dimensional anti-de Sitter space. Times are source proper times in units of the anti-de Sitter light crossing time. $B$ is stored radiation energy per area, $J$ is emitted power per area, and $B/J$ has units of time.

| Device and active harmonic indices | Bound on $10^6 B/J$ | Stationary pressure test |
|---|---:|---|
| [Two paths with both feedback loops in opposite orders](cascade/README.md), $2\le n\le1{,}300{,}000$ | Below 201 | Passes at a fitted setting for each age |
| Reciprocal filter alone, same indices | Below 201 | Passes at a fitted setting for each age |
| Reciprocal filter alone, all $n\ge2$ | Below 176 | Passes at a fitted setting for each age |
| Same filter reversed, all $n\ge2$ | Above 1,070 required | Fails even with retuning in the tested family |
| [Grey splitter before a full filter](coherence/uncut.md), all $n\ge2$ | Above 1,000 at the first age | Fails there even before counting loops |

The ceiling starts between 243.47 and 243.5 and stays below 860. Each passing case matches both required moments and uses the temperature left after paying for storage. The reversed bound is a contradiction under the assumption of an admissible state. It does not exclude reversing a device with a finite cutoff.

**Pressure sensitivity.** A [further check](stress.md) allows a small apparatus energy and varies the pressure of stored radiation from −0.10 to 0.45 times its density. With every nonzero degree active, a tighter estimate puts the forward value below 140 in the same units. The reversed device still fails. This check assumes isotropic pressure and leaves the scattering response fixed.

**A distinguishing prediction within the model.** More than 2.4% of the power of each fitted design falls beyond the original outer edge, yet more than 98.7% stays within $q\le2f$, where $q=\sin^3\theta$ and $f$ sets the nominal angular width. At the first age the numerical examples put about 7.38% beyond the edge. Resolving that tail could separate these sources from the earlier compact beam. It cannot identify the orientation of an otherwise identical reciprocal two-port. Measuring the reflected phase or the stored energy would provide additional information.

## What a physical source would still have to do

* [Keep the arms balanced](coherence/README.md). Splitting a thermal input preserves correlations between the two parts. Crossing the order of the loops cancels the difference signal in an ideal stationary network. Independent hot inputs, changing controls and noise from loss channels are different problems.
* [Maintain the work reserve](entropy/README.md). Simply turning every return into heat fails the two-epoch balance at the stated small inventories. An ideal 32-step cycle has a mean work yield over 5.22% of emitted energy per batch with full thermal resets and free control. This gives no minimum power at a finite operating rate.
* [Account for the apparatus](beam.md). We assign pressure $B/3$ to stored radiation, neglect hardware stress, assume appropriate cold inputs and allow ideal operations on spherical harmonics. Causality in each time channel does not establish spatial locality. The reciprocal device also relaxes earlier individual resonator requirements.

**Next test.** Evolve the forward reciprocal device from empty, including work done by varying its parameters. Couple the returned radiation to a finite reservoir and compute the force from the complete stress tensor. Compare the delayed arrival of the smooth tail with that of the compact beam at the expanding receiver. Until then, separate stationary solutions leave the changing launch unresolved. A directed thermal spectrum alone establishes neither plasma formation nor an observation of a higher-dimensional origin of the Big Bang.

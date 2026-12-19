# When the tide returns

**Ricardo Maldonado · HDblast · 19 December 2026**
[Illustrated brief](echo.pdf) · [Interactive calculation](https://maldonado-research.github.io/HDblast/arrival/#echo) · [Results](cases.csv) · [Reproduce](checks.md) · [Archive history](https://doi.org/10.5281/zenodo.17088132)

An expanding shell absorbs an outgoing pulse. The resulting gravitational disturbance travels back to the emitting layer. **Does the layer then emit a measurably different pulse?** In this five-dimensional model, the tidal response starts immediately at first return. The effect on the power emitted locally is strongly suppressed. And the wall's later tidal reversal cannot influence any light it receives back from the layer.

## What changes at the emitter?

Compare the physical solution with a smooth continuation of the same earlier source and core history, omitting the returning disturbance. The continuation is a mathematical reference. The physical wall absorbs all incident matter in the model. The change coming back through the gap is gravitational.

For a unit-rate quadrupole and a wall filled by a perfect radiation fluid, the [two independent evolutions](checks.md) give the following changes at emitter proper time 0.65. The anti-de Sitter length and light speed are one.

| Angular coefficient at the source | Smooth reference | With return | Difference |
|---|---:|---:|---:|
| Gap null tide | −0.014595895 | −0.018096251 | −0.003500356 |
| Local power at equal material age | 0.1309401052 | 0.1309401068 | +0.00000000162 |

The first magnitude increases by **23.98%**. The second increases by **0.01235 parts per million**. Each uses its own angular coefficient as the denominator. These are linear perturbations with unit initial drive normalization. The change in total luminosity integrated over the sphere vanishes at first order. There is no measurement of cosmic radiation in this table.

## Three tests of the explanation

1. **Can a message get back in time?** The [interval calculation](clock.md) places first return near 0.5049094 and the limiting last outgoing label near 0.7891000. A message from the wall must leave before its radius reaches 2.92471 to affect a subsequent emission that reaches it at finite time. The [previously calculated reversal](../HDBLAST_RECEIVER_TIDES_20261219/README.md) at radius 4.3956 misses that deadline. At this source radius even the wider class of admissible stationary discharges permits at most one complete wall–source–wall circuit. Multiple early signals can still travel in the same direction.
2. **How does the signal enter the source?** With $t$ measured from first return, the [incident tidal change](transmission.md) starts as $-0.02588739t$. The [local power change](leading.md) starts as $+0.00002571827t^5$ in the benchmark. A fixed material patch keeps only about 5% of this leading change because its area decreases. With the same launch the power first separates a finite-rate gas from a perfect fluid at order six in time, and two different finite rates at order seven. These are orders in elapsed time, all at linear order in angular amplitude.
3. **Could a different emitter produce the same power?** [Yes, if a local modulation is allowed](inverse.md). With no incoming change, a fitted drive reproduces the entire power trace. Near the limiting time it produces an intrinsic tidal change about nine million times smaller than the physical return. Given both ideal histories on the emitter, the extra drive and incoming gravitational data can be recovered separately in this model. Independent inversions recover [affine shear](inverse.md) and [null curvature](inverse_weyl.md). Neither attributes the incoming signal uniquely to higher dimensions.

## Scope and next test

This AI-assisted research calculation extends the [previous receiver study](https://doi.org/10.5281/zenodo.25402478) through the first return to the source. The [metric](evolution.md) and [curvature](curvature.md) derivations assume identical gaps, a stiff emitter, a fully absorbing receiver, and smooth one-sided data. They model a fixed angular mode of a prescribed discharge. They do not establish that a higher-dimensional blast occurred, that this perturbation is detectable, that a thermal plasma forms, or that the model is stable beyond linear order.

The next calculation is to propagate the altered emission **outward again**, measure it at the expanding wall on matched proper-time cuts, and separate the returning contribution from direct evolution of the earlier pulse. The source power coefficients alone cannot answer that question.

[Methods, primary literature and controls](checks.md) · [License](LICENSE)

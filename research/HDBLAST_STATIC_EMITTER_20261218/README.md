# How much radiation can a fixed emitting layer supply?

Ricardo Maldonado · HDblast · 18 December 2026 · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#emitter) · [Earlier timing study](https://doi.org/10.5281/zenodo.25398462)

**An explicit source can change the optimal strategy.** The [timing study](../HDBLAST_SHELL_TIMING_20261218/timing.md) allows arbitrarily intense pulses. Waiting until the expanding wall reaches radius 4 then gives a sharp upper limit on its radiation at radius 6. Here a thin source held at radius 1.8 has to support its own gravity and radiate without its surface pressure exceeding its energy density. In this example it is better to start immediately and emit at the greatest allowed power throughout.

Even with perfect absorption, that strategy reaches **49.62% of the earlier limit**. The comparison uses the same starting mass parameter of 8 in each of two identical interiors. At the final radius, $Y=a^4R$ measures radiation on the wall after accounting for expansion. All quantities use model units.

| Delivery model | Final mass per interior | Final $Y$ | Radiation density at 6 |
|---|---:|---:|---:|
| Unrestricted limit, absorption at 4 | 0 | 2.48582626 | 0.00191808 |
| Fixed emitter, highest admissible power | 3.94181751 | 1.23353243 | 0.00095180 |
| Fixed emitter, no emission | 8 | 0 | 0 |

The ratio compares two final wall densities. It is **not** the fraction of emitted energy that arrives. The bound applies to one radius, one geometry and a specified initial light cone. It does not constrain every higher-dimensional source.

## What changed

* [Emitter and receiver](source.md) joins a regular pure anti-de Sitter core to an outgoing null radiation region through a material surface. Its temporal junction condition places an upper limit on luminosity. This falls to zero with the remaining mass, preventing a complete discharge in finite time.
* [Why the fastest admissible source wins](optimum.md) proves the optimum over arbitrary measurable power schedules, including pauses and multiple bursts. It includes the response of the receiver and the change in the time available to the emitter.
* [Numerical bounds and conversion](checks.md) gives outward-rounded intervals and independent calculations. In an illustrative two-state law, 34.65% of the radiation is visible at the end of this maximum-total history. The optimum for visible radiation with this emitter remains open.

## What it tests

Any larger total yield from the stated source and wall equations would contradict the bound. A source at a different radius, an already propagating beam, different core stress, a moving emitter, a different wall equation of state or a nonradial signal changes the comparison. Testing stability of the fixed surface and deriving an emission law from a microscopic material are open problems. No regular central explosion, equilibrium plasma, observed extra dimension or cause of the Big Bang has been inferred.

This GitHub supplement follows the linked Zenodo edition and is outside that archive. It is a calculation within an assumed model, developed with AI assistance and checked internally. No claim of priority or external review is made.

## Reproduce

From this directory use Python 3.12 or later, with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B certificate.py
python3 -I -B independent.py
~~~

For the optional Gauss calculation use **python3 -I -B gauss.py** with mpmath 1.3.0 installed. [License](LICENSE)

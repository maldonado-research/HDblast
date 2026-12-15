# Can one source link two independent chains?

Ricardo Maldonado · HDblast · 15 December 2026

[Two-page brief](brief.pdf) · [Compare the gaps](https://maldonado-research.github.io/HDblast/independent/) · [Zenodo edition](https://doi.org/10.5281/zenodo.25256720)

**Yes, within this model.** A particle strikes two regions in succession. Each contains a prepared donor that can convert reversibly and has its own quantum chain, initially in its ground state. Conversion can give the particle enough energy to open an exit that would be closed in a single isolated encounter. When a wave escapes along one chain, the particle stays localized. No outcome sends a wave arbitrarily far along both chains.

This is a test of one possible energy transfer mechanism in HDblast. The produced pairs are represented by occupation bits. The model has no moving daughter particles, plasma scattering or cosmological expansion. It cannot establish thermalization, an extra dimension or the origin of the Big Bang.

## What changes when the chains are independent?

The [scattering argument](large.md) gives positive escape probability on each chain at full coupling, for every finite gap and normalized incident packet supported in the energy window 4.98 to 5.02. Positivity applies to the packet. It gives no useful minimum size for an experiment. The [dressing calculation](dressing.md) explains how simultaneous excitation can occur even though only one signal escapes.

For a **uniform energy density from 4.999 to 5.001**, compare the summed probability with the [shared chain](../HDBLAST_SEPARATED_20261215/README.md). All gaps are in model units. These are numerical estimates in parts per billion.

| Gap | Independent chains | Shared chain | Share of independent exits on the second chain |
|---:|---:|---:|---:|
| 0 | 12,576.84 | 2,107.04 | 50.1% |
| 0.25 | 250.99 | 717.85 | 51.6% |
| 1 | 13.14 | 12.61 | 89.3% |
| Large-gap limit | 12.14 | 12.14 | 92.9% |

At contact the two-chain value is about 5.97 times the shared value. At gap 0.25 it is only 35% as large. The equality in the last row follows from a limit taken **after** scattering and averaging over a fixed packet. Individual energies can retain interference.

**A separate test changes only the gap at fixed coupling 0.9391.** With the same uniform packet, both exits have positive probability for gaps up to 0.005 and zero probability for gaps of 1 or more. The [threshold proof](switch.md) gives the exact comparisons, a second example with a different conversion surplus, and the reason a power series at zero coupling misses the signal. The examples were chosen to straddle the opening.

## Check the result

* [Channel counts](channels.md) and [72 opening energies](levels.csv) give the thresholds used in both calculations.
* [Numerical method](numerics.md), [individual contributions](results.csv) and [gap comparison](gaps.csv) give three resolutions and the reported estimates. Blank shared-chain entries mean no comparison was computed.
* [Direct flux check](absorb_twins.md) uses a second representation at three gaps. An unmatched absorber undercounts escape at contact by about 4.6% despite passing a flux balance check. Grid agreement and matched currents provide numerical checks without certified probability error bars.

Keep the repository layout or extract the complete Zenodo study archive. From this directory, with Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0, run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B verify.py
~~~

The [replay](verify.py) reads the sibling shared-chain calculation and the embedded data in the [interactive page](../../site/independent/index.html). See the [workflow](../../.github/workflows/independent-environments.yml) for the pinned environment and [font notes](fonts.md) for rebuilding the brief.

## Related methods

[Wittrick and Williams](https://doi.org/10.1093/qjmam/24.3.263) developed a counting method for frequency-dependent stiffness matrices. [Cui and colleagues](https://arxiv.org/abs/2303.06584) discuss complex discretization of a continuous environment. Recent preprints by [Kremenetsky and Motovilov](https://arxiv.org/abs/2611.29441) and [Xu and colleagues](https://arxiv.org/abs/2601.02160) discuss multichannel continuation and simulation with memory. These are methodological connections. The proofs and numbers for this Hamiltonian require their own scrutiny.

AI-assisted research. Independent external review remains open. See [licensing](LICENSE).

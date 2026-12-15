# Who supplies the energy when the first particles form?

Ricardo Maldonado · HDblast · 15 December 2026 · [Two-page brief](brief.pdf) · [Interactive calculation](https://maldonado-research.github.io/HDblast/band/) · [Zenodo edition](https://doi.org/10.5281/zenodo.25253009)

**The answer can depend on how many donors were present and on a quantum phase invisible to either donor alone.** In this model a pulse switches reactions on and off. We count the energy supplied or recovered by that controller and the energy stored in the environment. This tests a possible error in interpreting particle production as heating by a primordial source.

## An example with a change of sign

Each donor slot is initially filled independently with probability $p$. A donor can turn into two particles, called daughters. Both daughter species start empty. The reaction can reverse, and daughters from the two families can scatter. The order of the first two conversions matters because each flips the same quantum spin about its own axis. A and B use different relative angles but have the same elementary coupling strengths.

In the example below, when only one donor is present the controller supplies energy. When both are present it gets energy back. The mixture changes continuously with filling. At **27% initial filling**, the sign with scattering on depends on the angle.

| Setting | Mean work, scattering off | Mean work, scattering on | Filling at zero work, off | Filling at zero work, on |
|---|---:|---:|---:|---:|
| A | +0.392% | **−0.307%** | 0.48074 | 0.20104 |
| B | +0.095% | **+0.350%** | 0.30214 | 0.44342 |

Work is a percentage of the initial **mean donor energy**. Values are numerical estimates at band center $\Omega=8$, excess donor energy $\delta=1/8$, duration $T=9.7$ and zero hopping $J=0$. A negative sign means the controller receives energy. There is no implied net gain over a cycle that also prepares fresh donors.

**What can be proved.** At the same $\Omega,\delta$, for every square pulse with $9.6\le T\le9.8$ and $|J|\le0.0005$, each setting has exactly one work zero at positive filling. Scattering lowers that threshold in A and raises it in B. With scattering on, A returns energy to the controller and B requires energy from it throughout $0.26\le p\le0.29$. These statements cover even periodic cubic lattices of side at least four in one to three dimensions and the limit of increasing volume. The thresholds in the table need not remain at those values when particles move.

The [proof for motion and dilution](lattice.md) bounds the hopping correction to both work per filling and its derivative. It also accounts for scattering between particles that started in **different** cells. At every positive filling in this example scattering increases daughter energy in A and decreases it in B. The change in work goes the other way in each case.

## Changing the environment

In the [earlier lattice calculation](../HDBLAST_LATTICE_20261215/README.md) an external rule reset the spin. Here the spin stays coupled to a quantum channel with infinitely many internal levels, a ground state and a continuous band of energies from $\Omega-2$ to $\Omega+2$. No clock erases its memory. The environment is initially in its spin-conditioned ground mixture. Moving the band also changes that preparation. The spin axes are transverse with relative cosine $s=3/4$ in A and $1/4$ in B. This is a different microscopic model.

The table gives the mean energy in daughters with scattering on **minus** that with scattering off, in percentage points of initial donor energy. The displayed numbers use both donors and $J=0$. The last column gives the direction of energy transfer between the controller and the system, the same for all four settings in that row at full filling.

| $\Omega$ | $\delta$ | $T$ | Change in A | Change in B | Controller |
|---:|---:|---:|---:|---:|---|
| 3 | 0 | 9.7 | +18.79 | −28.11 | supplies |
| 8 | 0 | 9.7 | +42.62 | −34.43 | supplies |
| 3 | 1/8 | 9.7 | +17.41 | −35.84 | supplies |
| 8 | 1/8 | 9.7 | +37.00 | −19.03 | receives |
| 3 | 3/2 | 11.7 | **+3.93** | +9.56 | supplies |
| 8 | 3/2 | 11.7 | **−5.62** | +6.68 | receives |

The signs of the daughter changes hold for **every** $0<p\le1$ and the controller directions hold at $p=1$, throughout the indicated time centers ±0.1 and the weak hopping range above. The numbers in the table are center estimates. The times, bands and detunings were chosen after exploring parameters. These are examples of possible behavior. They give no estimate of how typical it is.

Three checks make the energy accounting consequential.

* At $\delta=0$, in an isolated cell the controller pays exactly for the environment's excitation. The zero mean work in the earlier reset model does not carry over.
* At $\Omega=3$, $\delta=3/2$, $T=11.7$ and setting A, restricting the environment to its ground doublet predicts the **wrong sign**. It gives about −2.32 percentage points instead of +3.93. The [response calculation](bath.md) also shows why a single decreasing exponential misses the spin return signal. Two flips with a variable delay can probe the complex response needed for longer histories in this channel.
* [Smoothing the edges](ramps.md) at fixed pulse area preserves all the two-donor table signs for rise times through 0.30 at the indicated centers and $J=0$. Longer ramps have numerical checks. A small difference between work values can change sign. The filling theorem uses square pulses.

## Scope and scientific context

The model assumes the donors, phase, controller, energy scales and channel. The two-level spin and one internal channel per cell do not constitute a thermal bath. We have no expansion law, thermalization test or map from a higher-dimensional event to this initial state. No cosmological observations entered the calculation. The result is a check on proposed energy-transfer mechanisms. A [separate calculation](../HDBLAST_SLAB_20261215/README.md) replaces prescribed switching by a moving source and tests which work signs persist. Comparing surviving daughter distributions at equal source cost remains open.

The use of a semi-infinite chain has precedents. [Rufeil Fiori and Pastawski](https://arxiv.org/abs/0812.1009) analyze the return of an excitation in such a chain. [González-Tudela and Cirac](https://arxiv.org/abs/1705.06677) study emitters coupled to structured reservoirs. A [recent preprint by Jalali-Mola and colleagues](https://arxiv.org/abs/2610.39707) considers a different, quasiperiodic environment. [Weber, Huelga and Plenio](https://arxiv.org/abs/2312.05375) discuss the energy cost of dephasing in heat engines. These comparisons motivate tracking memory and work separately. None measures the parameters used here or supplies evidence of a higher-dimensional origin.

## Reproduction

Run from this directory with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. Keep [the interactive page](../../site/band/index.html) at its relative path. The [workflow](../../.github/workflows/finite-band.yml) pins a Linux environment. The tests run offline once the dependencies are installed.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

* [Integer evolution](bounds.py) and [the error proof](certificate.md) include an initial tail, an infinite-chain cut, exact integer recurrences, step errors and interpolation. [Rational lattice checks](lattice.py) propagate those bounds to moving particles.
* [The full spin calculation](check.py) uses both initial spin branches, derives their ground modes numerically and calculates work from switching. [The chart solver](curves.py) diagonalizes a reduced symmetric matrix. [The replay](replay.py) compares both with the integer calculation, checks the single-donor input and recomputes all 15,624 energy ledgers on the page.
* [Channel tests](bath.py) include the spectral formula, delayed flips, a boundary integral and a calibration bound. [Ramp tests](ramps.py) integrate the applied power independently of the final energy difference. The [font and build notes](fonts.md) explain how to regenerate the brief.

AI assisted with analysis, writing, implementation and internal checks. External scientific review is welcome. See the [license](LICENSE).

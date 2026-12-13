# Can two wavelengths share the energy of a contracting shell?

Ricardo Maldonado · HDblast Cloud 10 · 13 December 2026 · [Zenodo edition](https://doi.org/10.5281/zenodo.25140746)

[Three-page illustrated summary](brief.pdf) · [Findings and numerical checks](results.md) · [Equations and units](model.md) · [Data](results.json)

The [previous energy test](https://doi.org/10.5281/zenodo.25138060) found that an additional undamped wave would demand more energy than the shell could supply if the scalar driving it maintained its speed. Here the scalar is free to slow down. We put 0.1% of the fixed magnetic seed in harmonic 12 and the rest in harmonic 3.

* **When only the long wave drives particles**, the short wave grows until the scalar turns back about 16% of the way to the crest of its potential in both simulations. The shell continues to contract.
* **When both waves drive the same particles** in each of two equal regions, the currents curb the short wave and temporarily feed the long one. At the first local electric reversal the current accounts for 54.0% and 33.4% of the long wave's energy. This is less than 0.046% of the work delivered by the short wave. A separate phase-averaged continuation finds that the long wave later pays back more than it gained.
* **One common instantaneous odd current law fails a direct test** on these trajectories. When the long electric component vanishes, the two local fields are equal and opposite. The computed currents retain a nonzero average. The populations remember different histories. The [symmetry test](spatial.md#which-current-tests-survive-on-the-sphere) also applies to the explicit spherical profiles, although the actual transfer there remains to be calculated.
* **Geometry matters.** A smooth single harmonic on a three-sphere peaks at lower root mean square strength but higher local maximum than a uniform field with the same initial energy. The two-region model cannot reproduce all the smooth spatial rates.

The prescribed incident signals and the particle model are hypotheses. The short seed is equivalent to about 1.83 free excitations under one normalization. These calculations do not establish that the required modes or charges exist on a cosmological shell, that their energy thermalizes, or that a higher-dimensional event caused the Big Bang.

## Explore the tests

| Question | Calculation |
|---|---|
| When must an electric crest stop? | [Conditional field bound through multiple crests](screen.md) and [arithmetic checks](screen.py) |
| Can one projected current suffice? | [Ideal constraint and necessary impulse](rank.md) |
| Why can the long wave gain energy? | [Work signs, rate bounds, links to other projects and recent preprints](context.md) |
| What happens without currents? | [Independent seed scan and timing law](neutral.md) and [66 trajectories](neutral.json) |
| Can the short seed be treated as sharp? | [Coherent preparation and linear transfer](prep.md) |
| What keeps the first isolated dip positive? | [History integral and conditional proof](memory.md) and [event data](memory.json) |
| Does averaging over two regions give the spherical rate? | [Smooth profiles and verified moment bounds](spatial.md) |

The [planning record](design.md) predates the coupled survey. Its local digest is included for provenance. It was not independently timestamped. The comparisons are exploratory.

## Reproduce

Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and a C++17 compiler named g++. Start inside this directory or the extracted edition ZIP. A complete run recomputes the trajectories, proofs and independent controls. The script checks hashes before opening the archived inputs.

~~~sh
python -I -B verify.py
~~~

For a quick arithmetic and cross-study check use `python -I -B verify.py bounds`. The verification groups are `bounds`, `neutral`, `history`, `mix`, `step`, `transverse`, `control`, `single`, `sensitivity`, `later`, `later0` and `later1`. The last two repeat the extended runs at the finer step. The [driver](verify.py) uses temporary build directories. Its [input preparer](prepare.py) checks the [four input files](previous/inputs.zip) against their [hashes](previous/SHA256SUMS) before use. These are unmodified copies of the speed envelopes from [Cloud 9](https://doi.org/10.5281/zenodo.25138060) and the incident histories and reference calculations from [Cloud 8](https://doi.org/10.5281/zenodo.25137494). Verification works offline once dependencies are installed. To compare the inputs with both original releases, optionally run `python -I -B prepare.py /path/to/HDBLAST_ENERGY_RETURN_20261212.zip` using the [Cloud 9 download](https://zenodo.org/records/25138060/files/HDBLAST_ENERGY_RETURN_20261212.zip?download=1), which contains Cloud 8. Unpacked data under `base/` are reusable. The CI workflow is at `.github/workflows/two-waves.yml` in the repository and the edition ZIP.

The [survey](survey.py) compares all 42 cases against [stored results](results.json). Names end in the pulse index. `fine` is the primary run, `nf` the short-wave unscreened control and `crfine` the continuation. `shape24` uses 24 volume nodes. [compare.py](compare.py) checks agreement across solvers and variants. Run `python -I -B brief.py` with Matplotlib to regenerate the plots. PDF metadata can change the file hash, so regenerate in a separate copy if checking the distributed manifest.

Documentation and data use CC BY 4.0. Source code uses the MIT license. See [LICENSE](LICENSE).

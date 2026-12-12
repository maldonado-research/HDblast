# HDblast Cloud 8 | What stops the first electric surge on a contracting shell?

**Ricardo Maldonado · 12 December 2026**

[Three-page illustrated brief](brief.pdf) · [Numerical results](results.md) · [Model](model.md) · [Sources and comparisons](context.md) · [Zenodo edition](https://doi.org/10.5281/zenodo.25137494)

**In both simulations, the current carried by newly created particles stops the electric field growing at about 3.19% of the reference strength.** The field falls back through zero. With the current switched off, each field passes 10%. The current keeps growing even after the field peaks because earlier particles are still moving.

The proposed higher-dimensional event would need to supply energy to a hot universe. [Cloud 7](https://doi.org/10.5281/zenodo.25136221) showed why a prescribed wave history strained the energy budget for a trial charged species. This study lets the current act from the moment the incident signal reaches the shell. The calculation uses a small uniform patch, a tiny magnetic seed, one electron-like species, a local rule for pair creation and no collisions. The incoming signal is prescribed.

**Where the energy goes matters.** By the first return to zero after the peak, over 99.95% of the work done by the electric field on the particles has gone into accelerating them. A [bound on the pressure difference](model.md#a-lower-bound-on-the-pressure-difference) shows that this leaves the pressure concentrated along the field. The particles fail a necessary test of thermal equilibrium in the patch. We do not know how much energy will flow back to the field after the reversal.

## Three questions with different answers

| Question | Answer and scope |
|---|---|
| How high does the field rise? | The [two evolving shell calculations](results.md) peak at .03189882 and .03188965 in reference units. With fixed radius and scalar speed .156, the [finite acceleration proof](peak.md) puts the first maximum strictly between .031896 and .0318973. That proof covers the fixed drive only. |
| Does the field have to cross zero? | The fixed-drive simulation turns back up near .00010959. It nearly matches the first shell peak yet gives a different outcome. A [simpler oscillator](oscillator.md) and an [independent integral method](validate.md) test the mechanism and its sensitivity to how the charges move. |
| Could a different quantum current allow a steady rise to 10%? | A [conditional obstruction](rise.md) excludes reaching $0.1E_0$ by $t=.0016$ on a monotone conformal rise from a suitably prepared zero in a separate finite range of Dirac modes, subject to the stated geometry and drive bounds. This does not establish that a given history meets the hypotheses or exclude later rebounds. |

The [exact pulse comparison](benchmark.md) and [80 spin-block checks on the responding histories](spin.md) test the local production rule. Sharp pulses and endpoint conventions can change the answer substantially. Those tests leave the integrated quantum current unresolved. The evolving calculation is a kinetic approximation. The conditional Dirac proof uses different units and a fixed momentum range. Neither calculation is an ultraviolet limit, a demonstration of reheating, or evidence that a higher-dimensional event caused the Big Bang.

## Reproduce the work

From this directory in a clean checkout or the study ZIP, use Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0, GNU patch and g++ with C++17. The verification script checks [file hashes](SHA256SUMS) first. The [design note](scope.md) records the initial numerical plan and an earlier pilot. It was saved locally, without external preregistration. The mathematical comparisons, positive-minimum analysis and additional spinor tests extend that plan.

~~~sh
python -I -B verify.py
~~~

To run a subset, pass one or more task names after the script name.

| Task | What it checks |
|---|---|
| proofs | The conditional rise bound, fixed-drive peak brackets, oscillator, small initial transient and prescribed-pulse benchmark |
| inputs | The unchanged previous archive, four launches, 32 passive threshold crossings and [initial conditions](input.md) |
| shell | Two input shapes, two resolutions, split seeds, delayed switches and controls without current |
| changes | Step, transverse quadrature, cutoff, source and mass sensitivity |
| constant, integral | Fixed-drive controls including the fine time step at $g=.5$ |
| volterra | Independent integral calculation at $g=.5$ and its signed memory estimate |
| spin | Finite-interval spinor checks with two time resolutions and several endpoint conventions |

Each task uses stored comparison data. Running all tasks regenerates the inputs and independently tests the stored comparisons. The inputs task creates a local base directory by verifying and unpacking [the preceding study](previous/HDBLAST_SHELL_CURRENT_20261212.zip) and preparing its ancestors. No prior checkout or network download of research data is needed. [run.py](run.py) compiles the [solver](model.cpp) in a temporary directory. See [results.md](results.md) for the [data layout](runs.json). The optional [figure script](brief.py) uses Matplotlib to redraw the PDF. Redrawing may change its binary hash, so run verification first.

## Next discriminating test

Retain the same canonical momentum labels through a reversal. Compute the signed current from their evolving quantum states, widen the band with a specified subtraction and check the work and the current separately. Compare the time to energy return with an independently derived scattering time. If the energy returns before the pressure becomes nearly isotropic, a one-way conversion of the wave to heat would be a poor approximation. The global shell, the bounce, the particle content and observational constraints still require independent tests.

[License](LICENSE) · Documentation and data under CC BY 4.0, code under MIT. Calculations and internal checks were AI-assisted and have not undergone external peer review.

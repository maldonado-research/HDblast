# HDblast Cloud 7 | Can a quantum current fit the energy budget of a contracting shell?

**Ricardo Maldonado · 12 December 2026**
[Illustrated summary](brief.pdf) · [Zenodo edition](https://doi.org/10.5281/zenodo.25136221) · [Previous study](https://doi.org/10.5281/zenodo.25135595) · [Background and sources](context.md)

**The earlier electric field history cannot stay unchanged under the charged-particle assumptions tested here.** In two simulations of a shrinking shell, a growing wave lost energy to a reserve at a rate we had chosen. Could real charged particles behave that way? We gave them every advantage in one specific model. They could start in any quantum state and use the energy of the entire wave and reserve.

We added two readings of energy density, one at the beginning of a short interval and one at the end. The old model had **less than 16.6** available on that test. The particles alone would need **more than 30.9** by a simple bound. A sharper calculation including more particle momenta raises the minimum to **over 68.54**. At least one reading must be over budget. The sum tests whether both readings can fit. It does not measure energy produced.

**The discrepancy appears earlier too.** We repeated the test when the wave held only 1% of the reference density. At that earlier scale the particles need more than 39.9 against less than 18 available. The units and intervals differ, so compare each required sum with its own budget. See [the earlier test](early/README.md) and [the input checks](early/early.md).

## What follows

The calculation treats the wave as a uniform electric field in a local region. It assumes one electron-like species, a specified range of momenta, free quantum evolution in that field, no collisions, escape or magnetic deflection and no additional energy supply. Energy is a spatial average above the instantaneous negative levels. We use scaled densities, physical density times the fourth power of the relative shell radius divided by the square of the reference field. All these choices matter.

The bound applies to the specified interpolations of the earlier calculations and other histories that meet its inequalities. It does not validate the interpolation against all underlying dynamics. An earlier response of the field to the particles could change the answer. We have no evidence here of a higher-dimensional event, cosmic expansion or formation of a hot gas.

| Question | What was established | Where to check |
|---|---|---|
| Can a different initial state save the prescribed history? | Minimizing the two readings over incoming states still exceeds the budget. With the wider transverse range even any half of the interval suffices. | [Proof](endpoints.md), [stronger bound](annuli.md), [four interpolated histories](precursor.md) |
| What if the current is allowed to change the shell field? | In a separate, short restart experiment the electric field reverses in both histories. The rolling field supplied about 1% of the charged energy just after reversal. About 10% of the charged energy then flows back. | [Coupled local calculation](patch.md), [data](patch.json) |
| What would sustained transfer require? | For the original long wave, reaching the smaller comparison density by the deadline requires an RMS electric peak above 4.106 million times the reference under the stronger drive and positivity assumptions. | [Impulse and clock bounds](impulse.md), [eight trajectory checks](history.md) |
| Does the current reverse a field without continued driving? | Yes in the finite pulse tests. Matching the weak-field response reduces the shift of the first zero by a factor of about 16 between two cutoffs. Instantaneous current is harder to resolve. | [Release pilot](release/README.md), [19 new tests](current.md), [raw histories](current.json) |
| Can we reset the quantum vacuum partway through a pulse? | A prescribed smooth example shows that an abrupt reset at nonzero field can spoil convergence of the energy and current. | [Large-momentum proof](tail.md), [low-frequency response](linear.md) |

The interval **before** the reference crossing in the proof and the interval **after** the artificial reset in the local calculation are distinct experiments. The proof needs a much wider longitudinal momentum range. The pulse calculation has an outside drive and no shell. The impulse calculation uses the entire arrival and a far higher target. Symbols are local to each note. In particular the wave reference density is $10^{-25}$, while the relaxed long-wave target is $7.5\times10^{-8}$ in shell units.

The [local design](design.md) preceded the matched nonlinear pulse runs. The endpoint bounds, numerical refinements and trajectory comparisons are exploratory developments. The [release pilot](release/README.md) includes the decision to lengthen its observation interval after an initial run. None of these design notes is a public preregistration. The calculations use established physics and offer model-specific deductions, without claiming general novelty or independent peer review.

## Reproduce

Run from this directory on Linux. Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0, GNU patch and g++ with C++17. Matplotlib 3.10.8 is optional for the figures. The [public workflow](https://github.com/maldonado-research/HDblast/blob/main/.github/workflows/shell-current.yml) pins a container and hashes for the numerical packages.

~~~sh
python -I -B verify.py bounds
python -I -B verify.py patch histories
python -I -B verify.py release bands controls grids dense
~~~

With no arguments [verify.py](verify.py) runs all eight groups. Each checks [the file manifest](SHA256SUMS) and design hashes. The first command verifies the analytical margins and compares with stored data, including the precursor enclosures. The second regenerates the original launches and the local dynamics. The last recomputes the finite pulse histories. Allow several minutes per group. The shell tests call [prepare.py](prepare.py), which verifies and unpacks the [previous edition](previous/HDBLAST_QUANTUM_PULSE_20261212.zip) in an ignored base directory and prepares its inputs. No external data downloads are needed. Use separate directories for simultaneous runs of groups that prepare prior studies.

Run [brief.py](brief.py) to regenerate the illustrated summary. The paper archive includes the unchanged previous ZIP. Text, figures and data are CC BY 4.0. Code is MIT licensed. See [LICENSE](LICENSE).

## Next calculation

Begin before the strong wave develops. Specify how the charged field is prepared, allow its current to change the field throughout, and track the directional stress and energy carried out of the region. Test whether the resulting field departs from the passive history before the certified interval. The old resistance law alone cannot answer this.

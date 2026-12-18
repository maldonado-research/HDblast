# When should a pulse reach an expanding shell?

Ricardo Maldonado · HDblast · 18 December 2026 · [Three-page brief](brief.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/) · [Zenodo](https://doi.org/10.5281/zenodo.25398462)

**The best arrival time for total radiation can differ from the best arrival time for visible radiation.** In a closed five-dimensional anti-de Sitter model a shell grows from radius 2 to 6. The same initial bulk mass can be delivered early, late or in several pulses. The wall gravitates, and the calculation includes its tension, the pressure of returning waves and work done during expansion.

| Objective at radius 6 | Best arrival radius | Scope |
|---|---:|---|
| Total radiation on an initially radiation-free shell | 4 | Sharp limit over the stated radial histories |
| Total radiation with starting radiation density 1/8 | 5.384 | Same mass, potential and final size |
| Visible component with an initially empty shell and the specified conversion law | 2.26522 | Perfect absorption, additive hidden arrivals |

In the first experiment, a pulse arriving at radius 4 leaves **14.54% more** radiation at radius 6 than one arriving at 2. In the last experiment, an arrival at 2.265 leaves **2.47 times** the visible energy of one arriving at 4. The earlier arrival allows longer for conversion between the two states. The kinetic example uses hypothetical rates. All radii, times and densities are in model units.

## What fixes the answer

* **[The timing theorem](timing.md)** covers two identical retained interiors with nonnegative mass, fixed wall potential, expanding radius and bulk normal pressure at least as large as the magnitude of the current. For an initially radiation-free wall, arrival is optimal at the radius of the initial vacuum geometry’s circular light orbit, clipped to the allowed interval. The rays in this calculation move radially. The coincidence arises from the minimum of the shell’s expansion rate. Arbitrary pulse intensity is allowed. Finite pulses can approach the upper bound.
* **[An independent proof and the magnetic exception](budget.md)** use a single inequality for bulk mass and stored wall energy. In four saved electromagnetic simulations, the normal pressure need not satisfy the radial hypothesis. With the inherited field equation and sheet energy included, the combined radiation-like and scalar kinetic density after one more e-fold is less than $1.517\times10^{-10}$ of the fixed potential. This is a conditional ceiling on continuations of the saved states.
* **[An already occupied wall](warm.md)** shifts the optimum. **[The signed impulse test](audit.md)** covers 64,810 discrete histories. Ignoring normal recoil produces a spurious violation. **[The smooth pulse](vaidya.md)** checks the jump law by evolving an actual Vaidya–AdS region next to the wall in two coordinate descriptions.
* **[The bulk momentum balance](bulk.md)** extends the [earlier prescribed-background study](../HDBLAST_RADIAL_STRESS_20261218/README.md) to a finite, moving boundary. Reflection can supply inward momentum even when it transfers zero rest-frame energy. **[Matched scalar and particle pulses](collar.md)** can give the same entire wall history in a local solution. Bulk curvature, or its first normal derivative at perfect absorption, distinguishes them in this comparison.
* **[Conversion after arrival](visible.md)** includes coherent mixing, symmetric forward and inverse transfer, dephasing and the changing expansion rate. **[Interval bounds](visible_bound.md)** isolate the unique maximum of the single-pulse visible density for the stated rates. **[Can splitting the pulse help?](histories.md)** No, if every deposit enters the hidden state independently and nothing is exported. A [supporting line](tangent.md) and a variational argument bound all such histories. Coherent interference between deposits and selective escape remain open.

## Interpretation

These results constrain a model of a pre-existing gravitating wall. The material response, emission mechanism and initial geometry have to be supplied. The existence of a regular central source that prepares the optimal incoming data is unresolved. The local scalar construction requires a wall interaction that supplies its boundary condition. A coherent field or two internal populations can carry energy without any thermal spectrum. Neither a temperature nor an observed cosmological signal follows.

The model would fail its own consistency tests if, under the hypotheses of the theorem, a regular evolution exceeded the sharp total ceiling. A different angular distribution, negative magnetic pressure, a changing vacuum component or an asymmetric junction can change the bounds. A lower-dimensional effective model that reproduces the same wall history would also reproduce observables built only from that history. These results provide no observational evidence for an extra dimension or for the cause of the Big Bang.

## Reproduce

Use Python 3.12 or later with assertions enabled. The ten primary checks use only the standard library. Run them from this directory.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B bulk.py
python3 -I -B collar.py
python3 -I -B audit.py
python3 -I -B warm.py
python3 -I -B vaidya.py
python3 -I -B budget.py
python3 -I -B visible.py
python3 -I -B visible_bound.py
python3 -I -B tangent.py
python3 -I -B histories.py
~~~

The optional [58-digit check](highprecision.py) requires mpmath 1.3.0. It integrates in radius and uses a matrix exponential, independently of the interval code. Run it with **python3 -I -B highprecision.py**. To check the provenance of the [four initial states](starts.json), run **python3 -I -B budget.py ../HDBLAST_EMITTER_INTERFERENCE_20261203/runs** from the repository. Decimal input precision does not bound errors in the simulated histories.

The analytic results depend on the hypotheses in each note. Exact rational checks and numerical experiments test the calculations. The interactive curves are illustrations. [Source context](context.md) · [License](LICENSE). This AI-assisted study has undergone internal checks. It makes no claim of priority or external peer review.

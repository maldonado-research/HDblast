# When can a contracting shell start expanding?

HDblast · Ricardo Maldonado · 13 December 2026 · [Illustrated summary](brief.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25160852)

**The two archived signals can initiate a local bounce in this model. Whether they do depends on how the scalar field loses energy and how steeply its potential falls beyond the crest.** A first turn is a crossing of the expansion rate from negative to positive with positive derivative. The calculation starts with an existing, contracting shell. The signals are prescribed model inputs.

## What changes the answer?

An incoming signal pushes the scalar uphill. High potential energy can maintain negative pressure as the shell contracts. If the field rolls down too quickly, this opportunity passes. Damping can slow the descent. Too much damping on the ascent can also keep a field from reaching the top.

The new assumption transfers energy from the scalar to a radiation fluid at rate Γ times the squared scalar speed, starting at contact. The energy balance fixes the matching loss and gain once Γ is chosen. Its microscopic value is unknown. The parameter m sets the descent beyond a common crest. The incoming amplitude drops to zero immediately after the last file sample. The reflected flux continues.

| Descent m | Damping Γ | Signal 0 | Signal 1 |
|---|---|---|---|
| 0.045–0.055 | 0–0.05 | Excluded | Excluded |
| 0.045–0.055 | 0.90–1.10 | Turn | Turn |
| 0.045–0.055 | 2 | Turn | Excluded |
| 0.08–0.125 | 0.75–1 | Excluded | Excluded |
| 0.08 | 1.44 | Turn | Turn |

The ranges include every pair of values within the indicated rows. Both archived resolutions give these outcomes. The cases were selected during exploration. The gaps remain open. **Excluded** means contraction continues through a verified checkpoint. A later first turn is impossible under the same regular gravity equations if the potential stays between zero and its crest from the checkpoint and the turn retains at least 0.01% of the initial radius. The wider steep range uses an [analytic continuation](decay.md) from verified entry conditions.

For the second row the turn occurs between **3.47 and 4.34 proper model units after contact**, with 97.60–98.01% of the initial radius remaining. At Γ = 2 signal 1 stays at or below 0.001184 in scalar position up to its exclusion checkpoint, below the crest at 0.0012.

At m = 0.05 and Γ = 1, both turn between 3.757 and 3.775. The added radiation accounts for 4.40–4.44% of the instantaneous modified shell density for signal 0 and 4.03–4.06% for signal 1. At all enclosed turns the combined wave and charged density has magnitude below 5.7 × 10⁻¹⁵ in shell units. The fluid density exceeds this ceiling by a factor of over 60 billion. These numbers describe stored energy. The model leaves particle production, thermalization and a physical temperature unresolved.

### Could the waves supply that much radiation?

[The integrated work test](work.md) also counts energy transferred back and forth throughout the approach. Even summing the magnitudes of all exchanges, **the direct scalar–wave coupling transfers less than 9 parts in 100 million of the amount needed for the added fluid** on these turning histories. With signs retained, the magnitude falls below 1.6 parts in 100 billion. A separate conditional bound allows the path to change. A microscopic explanation of the assumed transfer would need to address this shortfall. [Check the numbers](work.py).

## What the checks cover

- [Equations and interval calculation](inclusion.md) · [60 rows](enclosures.csv) · [driver](enclose.py) · [interval integrator](enclose.cpp) · [fraction checks](fractions_check.py). The enclosures include bounded feedback from [one wave](waves.md) or [two specified polar waves](pair.md) and their local Dirac states. The assumptions include a finite momentum cutoff, restricted preparation and small seeds. Spatial transport, magnetic deflection and collisions are omitted. The previous many-mode growth calculation used different dynamics.
- [Necessary pressure and duration](pressure.md). For a turn within 3.6 units of the **last** crossing of H = −0.013058, the time average of the potential must exceed 97.93% of its peak under the stated conditions. [A sufficient condition for many waves](shoulder.md) assumes an entry state that remains unverified for these signals.
- [Duration and recollapse](control.md) · [52 numerical controls](control.csv) · [code](control.py). A separate model removes the waves and charges. Some turns end in renewed contraction. Other solutions keep expanding to the numerical stopping time. This clock starts at the last sample. The long-time conclusions do not transfer to the coupled calculation.
- [Literature, related work and source test](context.md). A higher-dimensional origin would require a source model with a distinguishing prediction. The receiver alone cannot identify the source from identical boundary histories.

## Reproduce

Keep the adjacent studies in the archive together. Run `python -I -B verify.py` in this directory with assertions enabled. The [verification script](verify.py) checks [hashes](SHA256SUMS), replays five earlier studies, runs the rational bounds, recompiles and reruns the interval calculation, checks the reported ranges and reruns the numerical controls. The independent pulse-duration study has its own full replay. The GitHub workflow uses Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and g++ with C++17. The interval calculation assumes the floating-point behavior specified in [the numerical methods](inclusion.md). Matplotlib is optional for rebuilding the illustrated summary with `python brief.py`.

These are AI-assisted research calculations with internal checks. External peer review and observational tests remain open. [License](LICENSE).

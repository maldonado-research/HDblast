# Can an echo change the onset of expansion?

HDblast · Ricardo Maldonado · 13 December 2026 · [Illustrated summary](brief.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25163479)

**Yes, in this model.** Take the same contracting shell and the same incident signal. Let the scalar field drive an initially quiet internal channel. Fix the channel’s far end and both archived signals produce a local bounce. Leave that end free and both signals reach a state from which a turn is excluded under the conditions below. Both ends conserve energy.

## What has changed?

The [previous calculation](https://doi.org/10.5281/zenodo.25160852) assumed that the scalar lost energy to a radiation fluid at a constant damping rate. The electromagnetic waves could not supply that transfer. Here we remove the assumed damping and its receiving fluid. An additional lossless field in an interval takes up energy, gravitates and can give energy back. Its action determines its force on the scalar and gives homogeneous pressure equal to one third of its density. The added field, its length, its coupling and its dependence on the shell geometry remain hypotheses.

The ideal channels act identically until a wave has time to return. The far end determines the sign of the first echo. At a fixed end the returned disturbance first slows the scalar and then reverses its motion. The field stays near the top of the potential long enough for negative pressure to reverse contraction. A free end drives the field farther down the potential. The long channel delays the echo beyond the tested interval.

| Parameter range | Fixed end | Free end | Long channel |
|---|---|---|---|
| Gentle descent, m = 0.05, z = 0.999–1.001 | Turn at 3.54–3.57 | Exclusion by 8.48 | Turn at 3.72–3.76 |
| Steeper descent, m = 0.079–0.081, z = 0.99–1.01 | Turn at 4.32–4.65 | Exclusion by 4.95 | Exclusion by 8.25 |

Here m sets the potential beyond its crest and z measures the strength of the channel response. Times are **proper model units from contact**. The short channels have round-trip time 2 on the conformal clock, corresponding to about 1.979 proper units. The long channel has round-trip time 10. The table covers each indicated parameter interval at both resolutions of both signals. The intervals were chosen during exploration. They leave many possibilities untested.

A turn is the first zero of the expansion rate with positive derivative. Exclusion times are deadlines for reaching a pressure obstruction. **Later recovery is excluded if the same gravity continues regularly, the potential stays between zero and its crest from that checkpoint and the proposed turn retains at least 0.01% of the initial radius.** Sustained expansion after a turn is open.

## Two ways to test the model

- At channel time 3.25 all cases are still contracting. One reading of the proper scalar speed would distinguish the three tested channels with an additive error up to 0.006 and exact timing. At m = 0.08, z = 1, the fixed channel returns over 66% of its energy at channel time 2.25 by the turn, on net, with radiation scaling removed.
- In a **separate controlled experiment**, impose two identical short velocity pulses one round trip apart. For positive stored energy after the first pulse, the second leaves exactly zero at a free end or four times the first energy at a fixed end. The second drive can extract energy or supply extra work. The same identity holds for the primary oscillator system at every positive mode count.

The [tests and tolerances](signature.md) refer to model variables. A physical measurement protocol remains to be developed. A tower of ordinary oscillators can reproduce the echo. Its presence alone cannot identify the number of spatial dimensions or explain the origin of the incoming signal. Reversible storage does not establish heating.

## Derivations and reproducibility

| Question | Derivation and checks |
|---|---|
| What exchanges energy with the scalar? | [Action, pressure, reflections and modes](channel.md) · [Direct mode sums](modes.py) |
| What if the number of oscillators is finite? | [Uniform errors](cutoff.md) · [Rational checks](cutoff.py) |
| How much can waves and charged states change the result? | [Feedback bounds](waves.md) · [Checks](waves.py) |
| How short could a fixed channel be? | [Strain and momentum tests](strain.md) · [Checks](strain.py) |
| How are the first turns verified? | [Interval method](enclosures.md) · [Driver](enclose.py) · [C++](enclose.cpp) · [48 events](events.csv) |
| What can be read before a turn? | [240 samples](snapshots.csv) · [Checks](signature.py) |
| What happens without charged states and electromagnetic waves? | [24 numerical controls](line.md) · [Code](line.py) · [Events](line.csv) · [2,240 history points](line_history.csv) |
| What has been done before? | [Precedents and physical scope](context.md) |

The enclosures include one or two specified active electromagnetic modes and their local charged states, subject to the [wave restrictions](waves.md). The charged model has finite momentum cutoff, small initial seeds and no spatial transport, magnetic deflection or collisions. The oscillator proof gives a sufficient count of 10¹³ for the stated approximation tolerance. It does not determine a necessary count or require summing that many terms. The incoming histories are prescribed, interpolated in amplitude and set to zero immediately after the final sample. An existing shell is already contracting at contact.

Keep the adjacent study directories together and run `python -I -B verify.py` here with assertions enabled. This checks [file hashes](SHA256SUMS), replays the previous six linked studies and tests this edition. The pulse-duration study has a separate full replay. The automated workflow uses Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and g++ with C++17. See the [interval assumptions](enclosures.md). Matplotlib is optional to rebuild the PDF with `python brief.py`.

AI-assisted research with internal computational checks. Independent external review and observational testing remain open. [License](LICENSE).

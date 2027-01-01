# Can the source supply the pulse?

Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted research supplement

[One-page brief](source.pdf) · [Source equations and controls](source/README.md) · [Original pulse and physical units](https://github.com/maldonado-research/HDblast/tree/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101)

A higher-dimensional pulse might push a field on an expanding shell uphill. The negative pressure during its slow descent can sustain acceleration. **Can a source deliver the required energy quickly enough?**

For the [stationary emitting layer](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_STATIC_EMITTER_20261218/source.md) at radius 1.8 with initial mass parameter 8, the short pulse would require the mass to fall to 0.547 when the pressure limit requires at least 7.013 to remain. Both short examples exceed what this layer can do.

A slower pulse with a different receiving field stays within the limit. The [calculation](source/README.md) gives **63.70 e-folds of acceleration** and then a radiation-dominated state. The result depends strongly on how effectively the field is driven. Holding the source history fixed while reducing the force coefficient by 0.2% gives 59.19 e-folds. The model starts with two existing emitters and an expanding shell. It assumes a phase and a conversion law. It does not establish thermalization or a cosmic origin.

## Separate tests of the short-pulse models

These tests refer to the original field and its narrower variant. Their results cannot be assigned to the slower source.

- [Duration and recollapse](limits/README.md) gives an ideal limit on the duration of a 99% radiation era if radiation has no net sink. At critical tension, the recorded late state reaches 1% curvature after about 59.71 more e-folds and stops expanding after about 62.02 if the same equations persist.
- [Thermal fluctuations](noise/README.md) shows how finite noise correlation and assumptions about the initial field can change which modes pass a trial launch cutoff. A spectator calculation supplies a sensitivity test. A coupled gravity, field and radiation calculation is still needed.
- [Waves during reheating](modes/README.md) finds substantial amplification in a band of scalar waves. The energy in a particular finite band remains small compared with the homogeneous scalar at the sampled crossings under the stated normalization. The [late bound](modes/decay.md) controls subsequent growth in that linear test. Nonlinear fragmentation remains open.

## Reproduction

Use Python 3.12, NumPy 2.3.5 and SciPy 1.17.0 with assertions enabled. Keep HDBLAST_IGNITION_20270101 beside this directory. Run from the directory containing this guide.

    sha256sum -c SHA256SUMS
    python3 -IB source/emitter.py
    python3 -IB limits/intervals.py ../HDBLAST_IGNITION_20270101/events.csv
    python3 -IB noise/test.py
    python3 -IB modes/modes.py
    python3 -IB modes/decay.py

The scripts check the archived results. The optional [brief generator](brief.py) and [wave figure generator](modes/plot.py) use Matplotlib 3.10.8. As with the [main study](https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_IGNITION_20270101), [CC BY 4.0 covers text and data and MIT covers code](LICENSE).

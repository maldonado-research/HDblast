# Reproducing the overlapping returns

[Study](README.md) · [Equations](evolution.md) · [Solver](cross.cpp) · [Tables](runs.csv) · [Finer grid](extra.csv) · [Traces](paths.csv)

## Commands

Use Python 3.12 with assertions enabled. Keep [the preceding study](../HDBLAST_BACKSCATTER_20261230/README.md) as a sibling directory. From this directory run

~~~sh
sha256sum -c SHA256SUMS
python3 -IB clock.py
python3 -IB opening.py
python3 -IB recapture.py
python3 -IB check.py
~~~

The four checks use only the standard library. With a C++17 compiler called c++, rebuild all 110 particle runs in two batches

~~~sh
python3 -IB run.py --check
python3 -IB run.py --check --extra
~~~

Replace **--check** with an existing output directory to write new tables. The first batch has 33 cases at 1,032, 2,064 and 4,128 steps. The second has 11 at 8,256. The replay compares every saved field, allowing absolute differences of $2\times10^{-10}$ or relative differences of $10^{-7}$ in cross-platform arithmetic. Separate assertions test signs and balances. The workflow runs the first batch and checks the finer table. With Matplotlib 3.10.8, **python3 -IB report.py** regenerates the nine-page report.

### Inputs

The nine [wave summaries](waves.csv) cover three drive settings on 320, 640 and 1,280 spatial cells. The previous [Zenodo edition](https://doi.org/10.5281/zenodo.25783906) supplies **launch.csv** for fine disabled and eight other input tables in its transfer/ supplement. The tables here reproduce those files. Each gives fresh power, emitter pressure divided by surface density, and fresh charge rate at 4,129 emitter ages. The solver interpolates linearly between knots. Replaying the particle solver does not refine these histories or implement the wave's microscopic drive.

To verify reductions from the full wave histories, follow the [raw data instructions](../HDBLAST_STREAMS_20261230/checks.md). Run the earlier supplement's **transfer.py --inputs RAW_DIRECTORY** with the original raw path, and **python3 -IB recapture.py RAW_DIRECTORY OUTPUT_DIRECTORY** here. During preparation all nine source tables were checked against those histories and the recapture extrema regenerated.

## Solver and recorded quantities

The [solver](cross.cpp) advances the shells and all active ray labels by a two-stage explicit trapezoidal method. It merges the families in increasing radius, interpolates the other directions there, and integrates the constraints for $a$ and $am$ outward using trapezoids. A clock extrapolation and mass predictor supply only the last cell. The actual launch uses the solved metric. Spacing within a family uses neighboring labels. At an emitter crossing the hit label is interpolated and the spacing extrapolated from the adjacent intact cells. The first hit time is the first nonnegative label extrapolated back to zero by its local slope. The method requires ordered labels within each direction and no returning contact with the receiver. Sampled checks cannot rule out events between steps.

For example, compile and run case A to print the complete time history

~~~sh
c++ -std=c++17 -O3 cross.cpp -o cross
./cross launch.csv 4128 .5 .25 .5 1
~~~

Arguments after the input file are steps, reflection fraction, conditional share at speed 0, speed 0 and speed 1. The optional next group is the gravitational coupling switch, receiver pressure ratio above tension and the change of share from speed 0 to speed 1. Defaults are 1, 1/3 and 0. A nonzero change progresses linearly from age 0.05 to 0.095. To add a third family append its conditional share and speed after this group. Its share comes out of the second family's initial allocation. Use [run.py](run.py) for the exact parameters.

* The tables record final shell variables and accumulated budgets defined in [the derivation](evolution.md). The indices 0, 1 and 2 are family labels. **first** and **v** entries use −1 for no contact by the deadline. Zero-weight rays are probes and can arrive before any nonzero contribution. In particular the transfer experiment has no weight at speed 1 until the ramp begins. The **hit** fields measure cumulative energy received by the emitter. **energy** measures the deposit on both faces of the receiver. **C02** and **tau02** refer to age 0.2. **paths.csv** samples 17 cases every 0.002 at 4,128 steps.
* **minD** is the minimum sampled label spacing divided by step, including the initial spacing. **mass** is the signed final difference between the radial constraint and the integrated receiver mass law. **badMass** accumulates the positive variance integral with the prefactor for unit omission, even in physical runs. **predicted** is the maximum absolute residual after subtracting that integral times one minus the coupling switch. **momentum** is the maximum integrated radial momentum residual. **action** is the maximum relative adjacent-label error in the angle and clock identity. **lag** monitors the relative last-cell clock extrapolation change.
* **inner**, **outer** and **kerr** monitor the two mass laws and the integrated acceleration law. **source**, **wall**, **charge**, **packets**, **pressure**, **flux**, **thrust** and **split** report maximum absolute balance errors for work, carried quantities and loads. The deliberately incomplete run violates the outer mass and acceleration laws.
* At 8,256 steps the largest corrected mass residual is below $1.4\times10^{-8}$ and the full-system angle residual below $9.7\times10^{-8}$. The smallest sampled spacing per label step exceeds 0.92. Across the 11 repeated cases the change from 4,128 steps is below $5\times10^{-8}$ in velocity and $2\times10^{-9}$ in deposit. These are empirical checks on fixed inputs. They give no rigorous bound on continuum error.

## Controls and limits

[check.py](check.py) tests the exact [moment construction](inverse.md), independent leading fronts from the preceding [inverse-radius solver](../HDBLAST_BACKSCATTER_20261230/front.py), label exchange, identical directions against one cone, and the sign and magnitude of the missing interaction. Along the two-direction family the sampled recoil changes sign between fastest speeds 0.9379 and 0.9380 on all four grids. This numerical bracket came from exploratory bisection. Uniqueness of a continuum root is open.

The transfer, centered and offset cases reuse the earlier [four-reading fit](../HDBLAST_BACKSCATTER_20261230/four.csv). They change an interpolated speed to a mixture of its endpoints with the same instantaneous mean. This preserves the pressure and net flux per incident intensity. It changes the inverse moment and which particles return. With the direct drive off, the old velocity +0.005160 becomes −0.006671. At 8,256 steps, comparing centered and offset to disabled, deposits change by about −0.00001221 and −0.00007303. The corresponding scalar changes are +0.00025596 and +0.00117864. No refit was made. These related histories and parameter choices were examined during development. They do not form a blind sample.

## Related work

* [Langlois and Sorbo](https://arxiv.org/abs/hep-th/0306281) study five-dimensional bulk graviton emission and bouncing from a cosmological brane. The present gap has two finite moving shells and prescribed reflection.
* [Moschidis](https://arxiv.org/abs/1812.04268) analyzes interacting massless Vlasov beams in anti-de Sitter gravity. [Asami et al.](https://arxiv.org/abs/2210.17112) treat five-dimensional rotating Einstein–Vlasov solutions. Neither establishes existence or stability for this moving boundary problem.
* [Wu and Most](https://arxiv.org/abs/2611.12831) describe a particle-in-cell approach to gravitating collisionless matter. An independent kinetic computation through folds would be a valuable check. [Ben-Dayan et al.](https://arxiv.org/abs/2612.13982) consider static photon shells with a cosmological constant. Equilibrium data cannot set these reflection fractions.
* [Zou](https://arxiv.org/abs/2612.46186) and the [related Maldonado study](https://doi.org/10.5281/zenodo.25776343) motivate asking how velocity distributions can escape inference from a metric. Here the stress laws agree locally for equal incident power, while spacetime histories can diverge. The [moment argument](inverse.md) uses established [Gaussian quadrature](https://dlmf.nist.gov/3.5#v).
* The November and December 2026 arXiv records above were consulted as preprints. These comparisons supply context. No priority or observational claim follows.

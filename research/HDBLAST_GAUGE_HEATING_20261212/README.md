# Can a hot gas help a shrinking shell start expanding?

**Yes in some simulations, provided a hot gas is already there.** The simplest particle model we tested cannot supply the required friction at the chosen scale. This study separates the question of what heat can do from the question of where it comes from.

[One-page chart](brief.pdf) · [Plan recorded after pilot runs](https://github.com/maldonado-research/HDblast/commit/577f2765a085834b7a63d807d831b16ed7336cad) · [Equations and checks](model.md) · [Numerical results](results.json) · [Zenodo archive](https://doi.org/10.5281/zenodo.25132061)

## The experiment

In our five-dimensional model a pulse reaches a closed shell that represents a possible universe. The pulse pushes a field up an energy barrier. A hot gas can slow the field, leaving energy near the top long enough for gravity to reverse the contraction. If the drag is too strong, the field can turn back before it reaches the top.

We tested two source vibrations. After the pulse ended, we transferred a small, specified fraction of the field's kinetic energy into radiation. We call that fraction the seed. The heat then increases the drag, which transfers more energy into radiation. The coefficient $K$ determines the strength of that feedback. Values of $K$ here are dimensionless and cannot be compared directly to the response rates of the [preceding study](https://github.com/maldonado-research/HDblast/tree/fd1f0a331171d8758e2a8918c015c5e3e375cfea/research/HDBLAST_HEAT_RESPONSE_20261212).

![Results by pulse, fraction of initial kinetic energy converted to heat and strength of thermal friction. The text below describes all four outcomes.](outcomes.png)

| Outcome in the 82 planned cases | Count |
|---|---:|
| Kept contracting past a radius where the equations prevent a turn | 21 |
| Field turned back below the barrier on its first attempt | 2 |
| Began expanding and reached radiation domination, but fell short of the size test | 18 |
| Still expanding at time 5,000 and met the radiation and size tests | 41 |

At $K=500$ with a seed of **0.01%**, pulse 0 produced a turn at time 7.51 and pulse 1 did not turn. At $K=625$ with a **0.0001%** seed, both turned but only pulse 0 passed the size test. At each of the six tested strengths from 650 through 10,000, all six seeded combinations passed. The grid was informed by pilot runs. These counts are neither probabilities nor observational evidence.

The size test assumes that all of the simulated radiation becomes ordinary visible radiation and that its subsequent expansion conserves entropy. We have no mechanism yet for this conversion. The [sensitivity calculation](model.md#how-much-expansion-counts) changes the assumed extra-dimensional scale from 50 to 10 micrometers and gives 35 passes at the alternative particle count. There is no fit to the observed universe.

## What the equations rule out

* **Starting from empty.** Thermal friction uses collisions and fluctuations in a hot gas. Its formal equation admits arbitrary start times when the radiation density is zero. A [bound on the starting energy](field_range.md) shows that no continuous start from zero stays within the assumed small departure from equilibrium. A separate process must create the first particles.
* **Too little friction.** For both specified ranges of starting conditions and any seed up to 1%, [a comparison proof](weak.md) excludes a return to expansion whenever $0\le K(t)\le10$. Even the most favorable increase in the expansion rate is below 0.0123 while the initial deficit is at least 0.0135. The proof applies between the tested points as well.
* **The simplest periodic field.** The field must cover the distance up the barrier before its potential repeats. Combining this with the thermal coupling gives $K<6.418\times10^{-14}N^2$ at our 50 micrometer benchmark, where $N$ counts how many times the interaction angle winds per field period. A single winding is deep in the excluded range. Even **12,480,000 windings** would be insufficient under these assumptions. No large winding is derived here. A different field or a potential with more than one branch could change the bound.
* **Too much friction.** With at least 1% seeded and $K\ge92{,}000$, [a second comparison proof](ascent.md) shows that both fields turn back below the crest before time 0.1. The proof only covers the first attempt.

The mathematical results assume the given post-pulse laws and starting intervals. They do not rule out a higher-dimensional origin of the Big Bang.

## The next physical test

[One gauge wave](vacuum.md) already exposes a problem with leaving the pulse unchanged through particle production. If the same interaction was active from first contact, an unscreened linear wave would demand more energy than the cold trajectory allows. The calculation tells us the approximation must fail. It cannot predict how much of that energy becomes heat.

A [nonlinear follow-up](uniform.md) tests a single spatially uniform gauge configuration that can transfer energy continuously to radiation. Under the measured bounds on the interpolated driving motion, even full conversion supplies less than **one part in 5.77 billion** of the energy needed for the thermal formula at the tested speeds. This excludes that particular route to the initial gas. Spatially varying waves and strong changes to the incoming motion remain open.

The next test should evolve the field and gauge waves together **during** arrival. Subtract work from the field as the waves grow, allow interactions to stop the growth, and check whether a nearly thermal bath appears before the first climb fails. If a separate mechanism switches the coupling on only after arrival, its energy cost and timing must be included. [Research context](context.md) lists the closest comparisons and limits on using a pure gauge gas.

## Repeat the study

Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and the system `patch` program. Run in this directory within the repository or the complete Zenodo ZIP. The first commands test the bounds and stored results. The last repeats all 14 groups of transport and evolution checks. The [workflow](../../.github/workflows/gauge-heating.yml) pins the numerical wheels.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -I -B weak.py
python -I -B ascent.py
python -I -B vacuum.py
python -I -B uniform.py
python -I -B verify.py
python -I -B verify.py all
~~~

For a single group use `python -I -B verify.py 16384-0-main`. To regenerate data in a temporary directory, run the commands below. The collection step replaces the local results file after checking all groups. Optional plotting uses matplotlib.

~~~sh
out=$(mktemp -d)
for mix in 0 1; do
  for n in 2048 4096; do
    python -I -B grid.py "$n" "$mix" cut "$out/$n-$mix-cut.json"
  done
  python -I -B grid.py 8192 "$mix" main "$out/8192-$mix-main.json"
  for task in main project fine collocation; do
    python -I -B grid.py 16384 "$mix" "$task" "$out/16384-$mix-$task.json"
  done
done
python -I -B verify.py collect "$out"
python -I -B figure.py
~~~

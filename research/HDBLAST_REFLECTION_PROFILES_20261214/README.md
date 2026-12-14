# Can the pulse amplitudes distinguish two reflecting boundaries?

Ricardo Maldonado · HDblast · Exploratory follow-up · 14 December 2026

[Parent detector study](../HDBLAST_FRONT_DETECTION_20261214/) · [Numerical comparisons](gain.csv) · [Reproduction code](replay.py)

The position where a wave crosses a fixed level can miss an overtake. A different observable is how the strength and shape of two pulses vary between observations. This test asks which of two prescribed background histories produced the signals. Both alternatives have the same number of spatial dimensions and the same launch positions.

**The strongest result depends on the size of the reflection.** A comparison using one gain for the entire pair preserves both labels across 28 numerical settings at reflection amplitudes ±0.3. With the same training and weaker reflections of ±0.125, it succeeds in 19 of those settings.

## What changes

The [reduced background](../HDBLAST_ANGULAR_RESOLUTION_20261214/background.py) uses a delayed signal with reflection amplitude $R$. Its sign changes the returned input to the shell evolution. The probe pulses then propagate on that background. This is a property of the preceding background model, distinct from a mirror acting on the measured probes.

Keep the aperture, launch clocks, centers, observation clocks and matched stress profiles in the [detector experiment](../HDBLAST_FRONT_DETECTION_20261214/methods.md). Each prescribed launch has unit integrated squared stress. The simulation uses each background to calibrate that stress. The decision rule sees only the simulated readings. Knowing which of the two source designs was applied is assumed. The use of controlled sources of equal strength is a strong assumption.

For each source design use only input history 0 for training and only history 1 for testing, then exchange their roles. On the training history use the local angular wave solver with 960 steps at $R=-.3,+.3$. Test both signs on the other history with 1,920 local steps and six combinations of the periodic solver, with 1,280 or 1,920 steps and terminal frequencies 6,144, 12,288 or 24,576. Repeat the tests at $R=-.125,+.125$ with the original training templates fixed. These weaker settings were added after examining the first comparison. This is an exploratory stress test. The same physical inputs recur across grids.

## Readings and classification

For each of two pulses at each of two clocks take 445 overlapping box averages of the magnitude of the two polarizations. Let $x_{ij}$ be this vector for launch $i$ at clock $j$. Stack the four vectors by launch then by clock to form a 1,780-entry vector. No template translations or geometric arrival data enter this comparison. Evaluate five data choices.

| Column value | Transformation of the simulated readings |
|---|---|
| `absolute` | Keep the absolute amplitudes in model units. |
| `common` | Divide the entire stack by its Euclidean norm. A common positive gain cancels. |
| `per_launch` | Normalize both clocks jointly for each launch, then give the two launches equal weight. |
| `per_snapshot` | Normalize each of the four snapshots separately and give them equal weight. |
| `clock_ratio` | Use the two log ratios of the later to earlier norm, one for each launch. |

For each transformation let $a,b$ be the two training vectors in order of increasing $R$, and set

$$
 n=\frac{b-a}{\|b-a\|},\qquad z=\frac{a+b}{2},\qquad T(x)=n^T(x-z).
$$

The nearer training template is the positive one if $T>0$. For test vectors $u,v$ corresponding to negative and positive $R$, a pass requires both $-T(u)>0$ and $T(v)>0$. This test of both noiseless labels is stricter than correctly classifying just one of them. The two margins are stored separately. The worst margin divided by $\|b-a\|/2$ is `relative_worst`. Positive margins characterize these discretized cases only.

## Relative calibration

In the common-gain test the two templates are unit vectors, so $n^Tz=0$. On a correctly classified sample, multiply the second launch by a positive gain $r$ before normalization. The score has the sign of

$$
 n_1^T x_1+r n_2^T x_2 = A+r B .
$$

If $AB<0$ the nearest zero on the log-gain axis is at distance $|\log(-A/B)|$ from zero. Otherwise the sign persists for every finite positive gain. The smaller distance for the two test labels gives `log_gain` on successful common-gain comparisons. This is an exact sensitivity formula for a specified pair of numerical vectors. It assumes one constant gain per launch across clocks. Additive noise or a drift between observations is a different problem.

## What survived a change of solver

The table counts settings where **both** signs were classified correctly. Columns refer to the test solver. Each local column includes two designs and both choices of training history. Each periodic column repeats those four comparisons at six numerical settings. These are dependent numerical controls, with no interpretation as 28 independent experiments.

| Data choice | Local ±0.3 | Periodic ±0.3 | Local ±0.125 | Periodic ±0.125 |
|---|---:|---:|---:|---:|
| Absolute amplitudes | 4/4 | 24/24 | 3/4 | 15/24 |
| One common gain | 4/4 | 24/24 | 1/4 | 18/24 |
| Separate gain per launch | 4/4 | 15/24 | 3/4 | 6/24 |
| Separate gain per snapshot | 4/4 | 0/24 | 1/4 | 0/24 |
| Log ratios alone | 4/4 | 0/24 | 2/4 | 0/24 |

For the stronger pair, both the absolute and common-gain tests pass all the settings tried. The common-gain rule keeps relative information across launches and clocks. The smallest distance to a tie in log gain over the 28 stronger comparisons is 0.02591469 when rounded down to eight decimal places. Since $-\log(.975)<.02591469$, **varying the gain of launch 2 by up to 2.5% relative to launch 1 preserves every stronger-pair label** on this finite set. This statement holds with the decision rule fixed. It covers neither arbitrary source errors nor noise. Training a different classifier after separately normalizing the launches changes the decision axis as well as the input.

The smallest signed score for the stronger common-gain test is about $2.68\times10^{-5}$. A perturbation of the normalized stack smaller than that in Euclidean norm preserves those labels at nominal gain because the axis is a unit vector. This is a separate guarantee, with no simultaneous gain change. Much smaller errors can matter under more general changes of the experiment.

At weaker reflection the same common-gain rule passes only **19 of 28** settings. Even local refinement can change the classification. Success on the stronger pair does not establish a continuous estimate of reflectivity, a distinction between four and five dimensions, or a detection of an overtake. Other backgrounds might reproduce these amplitude patterns. A useful next control would vary the source shape, amplitude drift and background parameters jointly, and require quantitative agreement across solvers before fitting any observations.

## Reproduction and scope

This exploratory follow-up is separate from the [archived detector study](https://doi.org/10.5281/zenodo.25180533). The same adjacent directories and [software requirements](../HDBLAST_FRONT_DETECTION_20261214/README.md#reproduction) are needed. The [workflow](../../.github/workflows/reflection-profiles.yml) pins the numerical packages. From this directory run

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
~~~

The replay computes all 280 rows. In the table, d1920 identifies the local mesh and s1280_6144, for example, uses the periodic method with 1,280 steps and cutoff 6,144. Use the optional `--write` flag only to replace the table.

AI-assisted model study with internal checks. The work has no independent peer review or observational confirmation.

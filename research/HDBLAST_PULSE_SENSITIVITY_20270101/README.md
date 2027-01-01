# How finely must the pulse strength be set?

**Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted follow-up**

[Main study](../HDBLAST_JOINT_20270101/README.md) · [22 histories](sensitivity.csv) · [Reproduce](sensitivity.py) · [Two length tests](../HDBLAST_JOINT_20270101/ruler.md)

The filtered shell can keep its radiation and accelerate for over 60 e-folds, yet miss the required scale if the pulse changes slightly. For the main $d=.035$ example, increasing the source power coefficient by **0.006%** already puts the launch momentum above the adopted cutoff. The nearby $d=.036$ design tolerates a 0.01% change in either direction in the samples. Neither survives a 0.1% change in either direction under both scale tests.

## What changed

Multiply the coefficient .96 in the [prescribed luminosity](../HDBLAST_JOINT_20270101/drive.md) by $q$. At a given state multiply both the derivative of the auxiliary source mass and the incident power by $q$. Equivalently, multiply the derivative of the auxiliary $b$ variable by $q$ and the incident wave amplitude by $\sqrt q$. Recompute the whole trajectory, including the source depletion, bulk gravity and thermal emission. A percentage change of this coefficient need not produce the same percentage change in the integrated energy. It does not represent a thermal fluctuation.

Fix the coupling at 12. Keep the [filter and local equations](../HDBLAST_JOINT_20270101/filter.md), reference length, visible entropy conservation after the cut and all five thresholds. The launching mode is still assumed to exist from the start. The initial shell is already expanding. The histories omit subsequent encounters with escaped radiation.

## Numerically bracketing the two decisions

The first pair of columns uses curvature $K<.001$. The second pair uses launch momentum $\chi<1$. Entries are **source multipliers**, so 1.00006 means 60 parts per million above the reference.

| Filter time | Fails curvature | Passes all five | Passes all five | Fails momentum |
|---:|---:|---:|---:|---:|
| .035 | .99914 | .99916 | 1.00005 | 1.00006 |
| .036 | .99967 | .99968 | 1.00057 | 1.00058 |

At .035 the last two values yield $\chi=.997557$ and $1.004939$. The failure is in the launch cutoff even though acceleration increases from 62.8314 to 62.8388 e-folds. Under continuous variation of the solutions and cut event, opposite signs bracket crossings. The samples give neither rigorous enclosures nor uniqueness or monotonicity. No probability distribution over source strengths is assumed.

The key amplification is in the dependence of accelerated duration on source strength. Specifically, the radius satisfies $\mathcal R_0\propto e^{N_c}r_c^{1/4}$, and $\chi$ is proportional to this radius. The following centered differences use the two trajectories at $q=1\pm10^{-4}$,

$$
 \frac{\log\chi(1.0001)-\log\chi(.9999)}{.0002}
 \simeq \begin{cases}736.99 & d=.035,\\733.40 & d=.036.\end{cases}
$$

The [allowed log-radius width](../HDBLAST_JOINT_20270101/ruler.md) is about .6604. Dividing by either slope suggests a total width near .00090 in $q$, consistent with the transition samples. Because the widths are similar, the advantage of .036 around $q=1$ comes mainly from where the reference sits in the interval. This narrow range is conditional on all the other fixed choices. Varying them together could change the conclusion.

## Verification and next test

From this folder run the following with Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0 installed and the main study next to this one.

```sh
sha256sum -c SHA256SUMS
python3 -IB sensitivity.py
```

The script uses up to three processes and checks the table, both original reference histories and four repeats with Radau in place of LSODA and the alternate thermal quadrature. To regenerate the table use `--write` in a copy without the CSV. Its comparison tolerances and balance checks come from [scan.py](../HDBLAST_JOINT_20270101/scan.py).

The next task is to propagate a physical distribution of incident waveforms and the [force correlations](../HDBLAST_JOINT_20270101/noise.md) into a spread of opening radii. An arbitrary change in source strength cannot predict this spread. [Haba](https://arxiv.org/abs/1810.09375) discusses interaction-dependent thermal noise in an expanding universe. [Gangopadhyay and collaborators](https://arxiv.org/abs/2603.11629) analyze finite noise memory in warm inflation. Their quantitative spectra depend on their own models.

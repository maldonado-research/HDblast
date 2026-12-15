# How many conversions distinguish two known sources?

[Study guide](README.md) · [Interactive comparison](https://maldonado-research.github.io/HDblast/resolution/) · [28 settings](design.csv) · [Computation](design.py) · [Independent audit](audit.py) · [Interval tests](sample_bounds.py)

One specific three-range count can distinguish the [original timing packets](../HDBLAST_TIMING_20261215/README.md) with an error below 5% using 15,800 ideal conversions. The rarer, apparently more distinctive tail needs over 3.9 million. Both statements use the fixed regulated model. They describe how well a measurement identifies one of **two known preparations**. The transfer sign then follows from the assumed model of these preparations.

## What is measured

Each trial is an independent, representative conversion under the same source label. The incoming parent energy is $\Omega$, the gap is $d=\Omega-P$ and $P/\Omega=\sqrt{0.9996}$. The pair energy gives the coordinate

$$
 S=\frac{E_{\rm pair}-P}{d}=1+\frac{E_{\rm pair}/\Omega-1}{1-\sqrt{0.9996}}.
$$

One unit is about 200.02 parts per million of $\Omega$. True $S$ lies in $[0,1.835]$. Read out one bit using an upper cut at 1.2, 1.374 or 1.7935, or accept the union

$$
 B=(1.055,1.188]\ \cup\ (1.366,1.557]\ \cup\ (1.728,\infty).
$$

The union collects several parts of the spectrum where the minus packet has more weight. It was chosen by inspecting the model. No global optimality is implied. At least four single thresholds give zero separation even with perfect readings, by the [sign changes of the exact tail difference](bins.md). Numerical estimates of these thresholds are 1.100456, 1.279008, 1.485178 and 1.690979. At the parent energy itself the **negative** mean-shift packet actually puts more probability above the cut.

For a known independent centered Gaussian error of standard deviation $\sigma$ in $S$, integrate $\Phi((S-c)/\sigma)$ against the [conditional spectrum](projector.md) to predict an observed upper count at $c$. Take alternating sums at the five edges for $B$. Use exact sharp events at zero width. The detector model has unit acceptance and no backgrounds, saturation, offsets or clipping. The broadest settings allow observations far outside the true kinematic support.

## Fixed sample test

The labels have equal prior probabilities and mistakes cost the same. Write $0<a<b<1$ for the two bit probabilities, **sorted anew at each setting**. The likelihood ratio of $n$ independent bits increases with the count. Choose the label of higher acceptance for count at least

$$
 k=\left\lceil\frac{n\log[(1-a)/(1-b)]}{\log[(1-a)/(1-b)]+\log(b/a)}\right\rceil.
$$

Ties have equal costs. With $X_p\sim{\rm Binomial}(n,p)$ the minimum average error is

$$
 R_n=\tfrac12\big[\Pr(X_a\ge k)+\Pr(X_b<k)\big].
$$

This risk is nonincreasing because one can always ignore the last observation. The numerical search brackets the first $n$ at or below 5% and verifies both $R_n$ and $R_{n-1}$. The audit computes relative binomial masses recursively from the mode. Both numerical methods use floating point. In the table, −1 means the target was missed at the search cap of a billion conversions. A finite sample result is conditional on the assumed bit probabilities.

| Bit retained | Ideal | 10.001 ppm rms | 20.002 ppm rms |
|---|---:|---:|---:|
| Above 1.2 | 76,304 | 171,124 | 1,036,201 |
| Above 1.374 | 66,044 | 124,547 | 729,588 |
| Above 1.7935 | 3,972,596 | 11,057,274 | 10,206,186 |
| In $B$ | 15,592 | 38,952 | 447,360 |

With ideal readings the numerical probabilities for $B$ are 0.309609 and 0.321854. Choose minus for at least 4,923 successes in 15,592. At the modeled rate of $6.52221613\times 10^{-8}$ per parent, the expected number of independent incident parents to collect this many conversions is about **239 billion** even with perfect efficiency. This is an expected waiting cost. It gives no assurance of collecting the specified sample in a fixed exposure.

The estimated ordering of the two probabilities for $B$ reverses between widths 0.1 and 0.2 (roughly 20 to 40 ppm). By continuity this predicts a width with no information in this bit. The reversal comes from numerical integration. Extra blur can sometimes help a particular compressed bit while still discarding information from the complete energy measurement.

## Bounds that allow for scattering error

Use the [outward bounds](bins.py) independently of the point estimates. The most separated probability endpoints make the classification problem easiest. For any fixed count cutoff, increasing the lower probability or decreasing the upper one increases the error. Taking the minimum over all cutoffs preserves this ordering. At the easiest endpoints the program encloses the optimal likelihood cutoff. At the hardest endpoints any successful cutoff gives a sufficient bound.

| Event and endpoint choice | $a$ | $b$ | Conversions | $k$ | Interval conclusion |
|---|---:|---:|---:|---:|---|
| $B$, easiest | .309598 | .321858 | 15,500 | 4,894 | Minimum mean error above 5% |
| $B$, hardest | .309619 | .321849 | 15,800 | 4,989 | Each error below 5% |
| Above 1.7935, easiest | .00003673976 | .00004743990 | 3,900,000 | 164 | Minimum mean error above 5% |
| Above 1.7935, hardest | .00003676293 | .00004743216 | 4,100,000 | 172 | Each error below 5% |
| $B$, bounded perturbations | .313726 | .317729 | 150,000 | 47,359 | Each error below 5% |

For each tail the [interval calculation](sample_bounds.py) starts from the exact integer binomial coefficient. Below-cut errors use the complementary count of failures. Ratios of successive masses decrease along the upper tail. A geometric bound controls the omitted terms to $10^{-20}$. The rare cut thus needs over 246 times as many conversions as $B$ for the same average error target, even allowing for the scattering enclosures.

The last line permits any errors bounded by $|S_{\rm obs}-S|\le0.001$ per event, about 0.2 ppm of the parent energy. For **each realized sequence**, the measured count lies between the true counts on the eroded and dilated sets of [the bin analysis](bins.md). These bounding counts are binomial under independent true draws. The perturbations themselves can be correlated. The Gaussian examples have unbounded tails, so this last guarantee does not apply to them.

## Measurement context

Ill-conditioning in [gamma-spectrum unfolding](https://arxiv.org/abs/2511.16687) and the importance of a [forward detector model in radio reconstruction](https://arxiv.org/abs/2510.21925) motivate testing counts in measurement space. These studies concern other systems and supply no HDblast data or calibration. Real measurements would need efficiency, response shape, systematic uncertainties and correlations. For one unknown constant offset see the [phase statistic](phase.md).

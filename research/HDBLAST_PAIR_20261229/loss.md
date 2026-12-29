# Does the count test survive a lossy detector?

[Exact arithmetic check](loss.py) · [Ideal measurements and switching work](thermal.md) · [Release data](thermal.csv)

**At 95% efficiency the two predictions for the frequency of odd counts stay at least 12.63 percentage points apart** under the assumptions below. This example allows a small parity violation before detection and unknown background counts. It requires access to all five oscillators in repeated preparations. It is a proposed test of the finite dynamics, with no astronomical counts supplied.

## Fix the comparison before fitting

After the hypothetical sudden release, let $N=\sum_i N_i$ and $E_f=\sum_i n_i\langle N_i\rangle$, with frequencies $n_i=1,2,2,2,2$. The three displaced, two-level B calculations at coupling 10 have $E_f=6.42424,6.53038,6.53991$. Take $6.4\le E_f\le6.6$ as an illustrative **input condition** covering them. This interval is selected from the simulations. A test would need independent energy calibration. It is no confidence interval for a continuum energy.

* The pair hypothesis allows any count distribution in that band with $\Pr(N\text{ odd})\le\epsilon=0.01$. The exact dynamics predicts zero before losses.
* The alternative is a product of geometric thermal count distributions in these five oscillators with $E_f\ge6.4$. Each mode may choose its own temperature.
* Detect each quantum independently with fixed mode efficiencies $\eta_i\in[\eta,1]$ for $\eta>1/2$. Add independent Poisson background counts with total mean $d\in[0,0.1]$ per trial. Allow different efficiencies and backgrounds within these ranges for the two hypotheses.

## A certificate from the mean and the parity sector

Write $\Pi$ for the expectation of minus one raised to the **detected** total count. Before background, conditional parity is $\prod_i(1-2\eta_i)^{N_i}$ by the binomial theorem. On even totals it is at least $a^N$ with $a=2\eta-1$. Use the decreasing or constant line

$$
 L(x)=a^6+(x-6)(a^8-a^6)/2 .
$$

Convexity places $a^N$ above this line at every even nonnegative integer. There is no even integer strictly between 6 and 8. On odd totals the conditional parity is at least $-1\ge L(N)-2$, since $L(0)\le1$. Now $\langle N\rangle\le E_f\le6.6$, so the mean conditional parity is at least $L(6.6)-2\epsilon$. Independent Poisson counts multiply parity by $e^{-2d}$. When the bracket is positive this gives

$$
 \Pi_{\rm pair}\ \ge\ e^{-0.2}\left(0.7a^6+0.3a^8-2\epsilon\right).
$$

For geometric counts with means $\nu_i$, the generating functions and $\sum_i \nu_i\ge E_f/2$ give

$$
 \Pi_{\rm thermal}=e^{-2d}\prod_i (1+2\eta_i\nu_i)^{-1}
 \le (1+6.4\eta)^{-1}.
$$

The inequalities are conservative in opposite directions. Without leakage or background, the pair upper bound on odd probability is attained in the enlarged count class by putting probabilities 0.7 and 0.3 on six and eight lowest-mode quanta. The alternative lower bound is attained by putting all the energy into a single thermal mode of frequency two at the minimum efficiency, with the others in vacuum. The latter construction allows unequal temperatures.

## Counts needed

The odd probability is $(1-\Pi)/2$. The verifier uses $1-t+t^2/2-t^3/6$ at $t=0.2$ as a rational lower bound on $e^{-t}$. Values below round outwards.

| Efficiency floor | Pair upper limit | Thermal lower limit | Guaranteed separation |
|---:|---:|---:|---:|
| 89% | 0.42684 | 0.42532 | None from this bound |
| 90% | 0.41248 | 0.42603 | 0.01356 |
| 95% | 0.30305 | 0.42937 | 0.12632 |
| 99% | 0.14989 | 0.43184 | 0.28195 |

At 95% classify an observed odd frequency below the midpoint of the exact bounds (about 0.36621) as the pair case and above it as thermal, with ties assigned to either side. For independent trials with gap $s>0$, Hoeffding bounds each one-sided error by $\exp(-ns^2/2)$. Taking $\lceil6/s^2\rceil$ gives **376 trials** at 95% efficiency for each error below 5%. At 90% the same prescription gives 32,611. These are sufficient counts for a prespecified test, conditional on the input bounds, with calibration costs excluded.

**A smaller exact test.** At 95% efficiency use 158 independent repetitions and classify as thermal if at least 58 totals are odd. The verifier sums the binomial tails with exact rational arithmetic. With the rounded limits 0.30305 and 0.42937, the pair misclassification probability is below 0.04974 and the thermal misclassification probability is below 0.04743. The tails are monotone in the success probability. These limits also bound independent trials with individual probabilities satisfying the same inequalities by coupling each Bernoulli outcome to a uniform draw. No optimality claim is needed.

An arbitrary correlated alternative can imitate these counts. Detector saturation, bursts of false counts, incomplete mode coverage or a release that changes the initial energy band or parity can invalidate this design. A zero certified gap does not establish indistinguishability. The switch energy remains essential to interpretation.

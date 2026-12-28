# How much can one linear readout recover?

[Comparison](comparison.md) · [Individual fits](contrast.py) · [Find candidate weights](design.py) · [Exact certificate](certificate.py)

## The question

Keep A at the reference threshold. Suppose B's threshold is unknown. Can we choose a **single** linear combination of the percent change, rate and inferred mass that retains a large difference with the same sign for every B in a specified list? This asks how the inference changes when the alternative explanation is allowed a different receiver. The separate experiment with the *same* unknown receiver on both shells is in the [comparison](comparison.md).

Use the dimensionless vector $Y=(P,300k(3.75),m(3.75))$. The factor 300 simply rescales a coordinate. A change of units can be absorbed in the weights. For B setting $i$, define $d_i=\bar Y_A-\bar Y_{B_i}$ and $C_i=\mathcal C_A+\mathcal C_{B_i}$. The covariances retain all correlations within a history and assume independent incoming vacua across histories. The target is
$$
 T=\max_{x\ne0}\min_i \frac{x^T d_i}{\sqrt{x^T C_i x}} .
$$
All tabulated matrices are positive definite. The score uses a **signed** gap. Allowing each alternative a different sign, selecting the weights after learning the setting, or exploiting unequal variances as a signal changes the problem. A ratio of one is a convenient comparison scale and has no special statistical status.

For one specified alternative, Cauchy–Schwarz gives the maximum $\sqrt{d^T C^{-1}d}$, reached along $C^{-1}d$. At the two [matched B settings](matches.csv), the maxima are 5.64 and 3.79 on the 320-cell grid. The second falls to 0.57 if all off-diagonal covariances are discarded. Knowing how the measurements fluctuate together matters. The best weights for the first setting score only 0.71 at the second. The best weights for the second score 0.49 at the first.

## Design, challenge and refit

1. Use reference B and the two B settings fitted to A's percent change. From the [joint responses](joint.csv), weights proportional to $(-0.444040,-1,-0.595910)$ achieve ratios of 3.808, 1.413 and 1.413. The bound below verifies optimality for these three settings.
2. Freeze the full-precision weights. [Differentiate that readout directly](transfer.py) at 12 extra B thresholds. The lowest [new score](transfer.csv) is 0.915 at 0.91. A [640-cell repetition](fine.csv) gives 0.930. Several threshold values had already appeared in the mean scan. These are new tests of the frozen combination, not blinded data.
3. Compute the [full covariance](expanded.csv) at those thresholds. The quadratic forms reproduce the direct derivative widths. Refit on all 15 cases. These are now training cases. The best worst-case score becomes **1.228**. The binding B factors are 0.90, 0.91 and 0.915. This is an upper bound also for any larger set containing these same cases. A lower bound for these 15 need not hold in between them.

## Hypothetical measurement errors

Suppose the rates at each of the three radii in each of the two histories have independent, zero-mean fractional errors of equal RMS $\alpha$. Take radii, matter density and tension as exact. To first order the readout errors add the following matrix for **each** history, with $k=k(3.75)$ and $R=3.75$,
$$
 \alpha^2\left[2(100+P)^2 e_1 e_1^T+vv^T\right],\qquad
 e_1=(1,0,0)^T,\quad v=(0,300k,2R^4 k^2)^T .
$$
The same rate enters the last two coordinates. Treating their measurement errors as independent would miss the cross term. This prescription differs from the two independent measurement errors used in the single-radius example.

| Assumed error in parts per million | Best worst-case score | Binding B factors |
|---:|---:|---|
| 0 | 1.227781 | 0.90, 0.91, 0.915 |
| 100 | 1.116818 | 0.9188443, 0.90, 0.91 |
| 140 | 1.002436 | 0.90, 0.92, 0.93 |
| 141 | 0.999519 | 0.90, 0.92, 0.93 |
| 200 | 0.836268 | 0.9188443, 0.90, 0.93 |

Each row allows a fresh optimization. The error matrices are positive definite here. For any fixed weights giving positive scores, the scores fall strictly as the error increases. Continuity and compactness on the unit sphere then place the unit crossing strictly between 140 and 141 parts per million **for the 320-cell decimal tables**. The digits locate a property of this data set. They are not a proposed observational precision requirement.

## Checking the optimum without trusting the optimizer

[design.py](design.py) uses constrained optimization and refines the candidate active set. A separate [fraction-based calculation](certificate.py) treats the saved decimals as rationals. It rebuilds the reference gradients for $P$ from both endpoint derivatives, uses the listed mean $P$, and reads the B covariance matrices for the other settings. The columns pp, pk, pm, kk, km and mm are the upper triangle in the order of $Y$ above. A rational calculation can bound the optimization error independently of the numerical errors in the dynamics.

For a trial $w$, target $t>\epsilon>0$ and rational multipliers $p_i\ge0$ summing to one, check that $w^T d_i>0$ and $(w^T d_i)^2>(t-\epsilon)^2w^T C_iw$ for every $i$. This proves $T>t-\epsilon$. Take rational upper approximations $u_i\ge\sqrt{w^T C_iw}$ using integer square roots, then form
$$
 r=\sum_i p_i(d_i-t C_i w/u_i).
$$
Check positive definiteness of every $\epsilon^2 C_i-rr^T$ by its leading principal minors. For nonzero $x$ this gives $|x^T r|<\epsilon\sqrt{x^T C_i x}$ for every $i$. If a readout achieved at least $t+\epsilon$ everywhere, Cauchy–Schwarz would imply
$$
 x^T r\ \ge\ \epsilon\sum_i p_i\sqrt{x^T C_i x},
$$
a contradiction. Thus $T<t+\epsilon$. The certificate uses $\epsilon=10^{-10}$ for each listed case. It covers all nonzero real weights even though the numerical search fixes the second weight.

## Resolution and scope

At 640 cells, the reference, [two fitted settings](joint.csv), [0.91](fine.csv), [four sensitive settings](active.csv) and [seven remaining settings](remaining.csv) cover all 15 choices. The last seven use a batched reverse pass. The same rational certificate is applied to these new tables. The fine-grid optimum is 1.219876 without measurement error, 1.110067 at 100 parts per million and 0.834200 at 200. It is 1.000114 at 139 and 0.997222 at 140, so the crossing moves into the interval (139, 140). Report the sensitivity scale as **about 140 parts per million** for this error model. A small shift in a binding case can change the set of active constraints.

Keeping the weights optimized at 320 cells instead gives worst fine-grid ratios of 1.177, 1.088 and 0.829 at 0, 100 and 200 parts per million. Optimization on a grid and transfer to a different grid answer different questions.

The exact bound is conditional on the supplied moments, on independent histories and on the readout definition. It does not control the discrete field evolution, nonlinear stress fluctuations or variation in A. The source preparations and receiver choices are synthetic. The score cannot establish a hypothesis test, a new physical law or observational evidence for an extra dimension.

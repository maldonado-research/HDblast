# A test that cancels a common energy offset

[Study](README.md) · [Interval calculation](phase.py) · [Numerical spectrum](projector.md)

A miscalibrated energy zero can move many events across a threshold. In the static [two-source example](../HDBLAST_TIMING_20261215/README.md) one can classify the preparations without knowing that zero. The test does require the energy **scale**, representative sampling and a time-independent response. The slope of the calibration cannot be inferred by this procedure.

Use the pair energy $E_{\rm pair}=P+d S$, where $d=\Omega-P$. For a recorded value $X=S+b+U$, let $b$ be a fixed unknown shift and $U$ the independent measurement error. All values here use gap units. Write $\phi_X(t)=\mathbb E[\exp(it(X-1))]$ for the characteristic function of the recorded shift. Define

$$
 B_X=\phi_X(t)^2\,\overline{\phi_X(2t)},\qquad t=12.65 .
$$

This is a diagonal bispectrum. The frequency was selected by exploring the model distributions for a wide angular margin and measurable amplitudes. There is no new fit to observed data. Translation cancellation is a standard use of the bispectrum, as in [Bendory et al.](https://arxiv.org/abs/1705.00641). Related [phase function methods](https://arxiv.org/abs/1705.09846) address measurement error. The following calculation applies those ideas to these two quantum states.

## 1. What survives an unknown response?

Multiplication of characteristic functions gives, with $\chi(t)=\mathbb E e^{itU}$,

$$
 B_X=B_S\,\chi(t)^2\overline{\chi(2t)}.
$$

The phase factors for the unknown shift cancel. If the error is symmetric about zero and neither response factor vanishes, the multiplier is real. In particular the phase **modulo** $\pi$ is unchanged even when the second harmonic has a negative response. For Gaussian blur with any finite standard deviation $\sigma$ the multiplier is $\exp(-3t^2\sigma^2)$. A very small multiplier makes sampling difficult. A zero can destroy the test.

For the two exact inputs [phase.py](phase.py) encloses the true phases in radians as

$$
 0.20<\arg B_{S,+}<0.25,\qquad -0.25<\arg B_{S,-}<-0.20 .
$$

Both first-harmonic magnitudes exceed 0.143 and both second-harmonic magnitudes exceed 0.027. For each frequency form the average of the complex exponentials across all detected conversions. Use these two averages to form $\widehat B_X$. Choose the plus input if $\operatorname{Re}\widehat B_X\operatorname{Im}\widehat B_X>0$ and the minus input otherwise. At a vanishing component treat the decision as a possible error. This statistic identifies the two specified preparations. It does not determine the direction of transfer for an arbitrary incoming state.

## 2. Sufficient independent conversions for at most 5% error under either input

| Additive error model, plus any fixed offset | First and second angular tolerances, radians | Sufficient conversions |
|---|---|---:|
| No random error | 0.0273, 0.1444 | 590,000 |
| Gaussian, standard deviation at most 0.05 | 0.0171, 0.1648 | 2,250,000 |
| Symmetric, standard deviation at most 0.05 | 0.0086, 0.1818 | 9,300,000 |
| Any centered distribution, standard deviation at most 0.015 | 0.0120, 0.0669 | 3,200,000 |

These are conservative upper bounds. The table assumes independent, identically distributed measurements with errors independent of the incident and outgoing energies. Standard deviations of 0.05 and 0.015 correspond to about 10 and 3 parts per million of $\Omega$. The unknown mean of any additive error can be absorbed into $b$. Clipping, background events and selection depending on energy require a different calculation.

For centered error the Taylor remainder gives $|1-\chi(t)|\leq t^2\sigma^2/2=\rho$. Hence the amplitude factors are at least $1-\rho$ and $1-4\rho$. For symmetric errors in the table both are positive. For general errors at $\sigma\le0.015$ their phase changes are bounded by $\arcsin\rho<0.01801$ and $\arcsin(4\rho)<0.0721$. The bispectral phase changes by at most the sum with twice the first contribution. For Gaussian errors use the exact factors $\exp(-\rho),\exp(-4\rho)$.

Let the two population harmonic magnitudes have lower bounds $L_1,L_2$. An empirical mean at angular distance at least $a_j$ from its population mean, or at zero, crosses one of two lines delimiting an angular wedge. The signed projection onto either inward normal is bounded in $[-1,1]$ and has expectation at least $L_j\sin a_j$. One-sided Hoeffding and a union bound over both lines and both harmonics give

$$
 P_{\rm error}\le 2\sum_{j=1}^2
 \exp[-n(L_j\sin a_j)^2/2].
$$

The two statistics may use the same events. In each row $2a_1+a_2$ plus any systematic phase bound is below 0.20. This keeps the phase inside its correct quadrant. The script verifies these inequalities using intervals.

## 3. Checking the phases

The earlier [timing calculation](../HDBLAST_TIMING_20261215/README.md) gives the four incident moment weights, the leading double integral and the bound on repeated conversions. The same bound applies to a sine or cosine weighted count since the real weights have absolute value at most one. We integrate at both harmonics, enclose the moments, use the proven intervals for $A,C$ and conversion probability, then multiply the two complex components explicitly. Here the frequency multiplies $S-1$.

The 112-node tensor rule uses the earlier interval root brackets. The analytic quadrature bound requires only one complex coordinate at a time. On the parameter-2 ellipse for the signed outgoing coordinate $z$ with real incident energy, $|\operatorname{Im}S|\le1.835(1.25)(0.75)<1.73$, since $S=(1+y)(1-z^2)$. On the ellipse of the standardized incoming square-root variable with $z$ real the bound is 0.66. The trigonometric factors thus have modulus below $e^{44}$. The other factors together are bounded by $104(6.3)^2(1.2\times10^5)e^{30}/4$ using the same spatial transform and polynomial bounds as before. Their product with $e^{44}$ is below $e^{110}$. This justifies the error $64e^{110}2^{-224}$ used before interval propagation.

Reproduce with **python3 -I -B phase.py**. The script loads the adjacent timing study's certificate. All numerical implications are conditional on the fixed Hamiltonian and interval implementation.

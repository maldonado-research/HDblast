# Stationary fits with a passive exterior

[Study](../README.md) · [Numerical checks](fit.py) · [Earlier matched filter](../../HDBLAST_THERMAL_ROUTING_20261227/beam.md)

**Reversing the loaded filter changes both the stored energy and the outgoing power.** At fixed settings, reversal of the capped filter raises the transmitted power by about 186, 282 and 457 parts per million at three model ages. After refitting, both orientations with the degree limit meet the storage test in these examples. With all nonzero degrees included, only the forward examples meet it.

These are numerical stationary comparisons for a straight guide of constant area and the original pressure law. They do not model a changing launch or a receiver. The storage test covers the filter itself, with isotropic pressure equal to one third of its stored energy per area. The exterior is outside that budget.

## What the load changes

Use the earlier reciprocal matrix $S$ at $u=\omega/\omega_c$ with time convention $\exp(i\omega s)$. Let the hot incident wave have unit amplitude. Put $T=S_{21}$, $R=S_{22}$, $\Gamma=(1-\cos\theta)/(1+\cos\theta)$. The outgoing and returning waves at the exterior port and the hot-side output are
$$
 b=T/(1-\Gamma R),\qquad a=\Gamma b,\qquad y=S_{11}+Ta .
$$
The power delivered to the guide is $\eta=(1-\Gamma^2)|b|^2=1-|y|^2$. The outward momentum is $\eta\cos\theta$. At fixed frequency the input vector to the filter is $c=(1,a)^\top$. Its stored energy per unit hot power is
$$
 E_f=\frac{i}{\omega_c}(S c)^\dagger (\partial_u S)c .
$$
Differentiate the filter matrix at fixed $c$. Differentiating the returning amplitude as well would include a response from outside the filter. The code checks power balance, reality and positivity up to numerical tolerance.

Let $P$ be the earlier degree-12 denominator, $\alpha=(1-\beta)^{1/24}$ and $r=Q^{1/3}$. At the same settings the two orientations have identical $T$ but different $R$. Their squared feedback denominators differ by
$$
 |1-\Gamma S_{22}|^2-|1-\Gamma S_{11}|^2
 =4\Gamma\,\operatorname{Re} P(i\alpha u)\,\operatorname{Re} P(iu)/|P(iu)|^2 .
$$
For $0<\beta<1$, as $u\to\infty$ we have $\Gamma\sim r^2/(4u^2)$ and $S_{11},S_{22}\to\sqrt{1-\beta},-\sqrt{1-\beta}$ respectively. Thus the reversed to forward power ratio is $1+r^2\sqrt{1-\beta}/u^2+o(u^{-2})$. The spectra differ even when that contrast falls below measurement sensitivity. This high-frequency statement alone does not give the sign of the integrated difference.

At grazing incidence $\Gamma$ approaches one. In exact arithmetic $|R|^2=1-|T|^2<1$ for every $u\ge r>0$ and $\beta>0$, so the denominator never vanishes on this interval. The smallest sampled denominator magnitude near the first fitted forward settings was about 0.989 in the forward orientation and 0.0206 in reverse. These are diagnostics from a grid of 5000 cosine values starting at zero. Retaining the complex phase avoids approximating a nearly unit reflection by an exactly unit, real amplitude.

## Fitted examples

Use $n^2$ copies at degree $n-1$. The capped case uses $2\le n\le1300000$. For each design independently solve for width $Q/f$, transmission scale $\beta$ and inventory $B/J$ at the material temperature implied by that inventory. Here $J$ is prescribed power per area. The table uses $10^6 B/J$, in millionths of the model light crossing time. The last column instead holds the forward settings and hot input fixed before reversing the device. Its power changes are comparison diagnostics without thermal readjustment.

| Age | Degrees | Forward | Reverse | Maximum permitted | Reversal power change, ppm |
|---:|---|---:|---:|---:|---:|
| 0.10001 | Capped | 8.905 | 189.42 | 243.48 | +185.76 |
| 0.10001 | All | 118.55 | 3261.30 | 243.48 | +185.69 |
| 0.30 | Capped | 8.582 | 172.96 | 366.49 | +281.93 |
| 0.30 | All | 88.81 | 2414.27 | 366.49 | +282.07 |
| 0.52 | Capped | 8.850 | 168.22 | 567.37 | +456.91 |
| 0.52 | All | 65.96 | 1757.34 | 567.37 | +457.95 |

The reversed all-degree rows are formal solutions obtained without the reserve inequality. They violate it. Root finding alone cannot exclude other solutions. The first capped forward fit has $Q/f\simeq1.18253807$, $\beta\simeq0.81691021$. It places 7.3833% beyond the old outer edge and 0.3429% beyond $2f$ in $q=\sin^3\theta$. At these same settings removing the feedback by setting $\Gamma=0$ raises total power by 3.41 parts per million. These small differences are numerical predictions of the specified model. They have no assigned observational significance.

## Reproduction and independent checks

Run with Python 3.12, NumPy and SciPy. Omit **--discrete** for a faster evaluation without the direct degree sum.

    OPENBLAS_NUM_THREADS=1 python3 -IB fit.py --discrete

* The integration uses angle $\theta$, with $x=\sqrt{n^2-1}/(1.8\Theta\sin\theta)$, $|dx|=x\cot\theta\,d\theta$ and $1/\omega_c=1.8r/\sqrt{n^2-1}$. Piecewise Gauss quadrature over angle and continuous degree index from 1.5 to 1300000.5 approximates the capped sum. The all-degree numerical estimate extends the upper bound to $2\times10^8$. The tests fit at 12 and 24 nodes per piece. The largest change across $Q/f,\beta,10^4 B/J$ and both tail fractions was below $5\times10^{-14}$ here. Mesh agreement cannot rule out common discretization errors.
* At age 0.10001 the direct option checks both capped fits by summing all 1299999 indices exactly once with 12-node angular quadrature. It compares the power ratio, relative cosine deficit, scaled inventory and tail fractions. The largest absolute difference was below $5\times10^{-14}$. A separate unloaded fit recovers the earlier capped forward calculation.
* To check stored energy, set both filter inputs to zero after establishing a stationary phasor. For this check disconnect the exterior at that instant. In units of $1/\omega_c$ the subsequent free output is $\sum_j q_j\exp(p_j t)$ where $q_j=(\operatorname{Res}_{z=p_j} S)c/(iu-p_j)$ and $p_j$ are the poles. Integrating its squared norm gives $\sum_{jk} q_j^\dagger q_k/[-(\bar p_j+p_k)]$. This independent residue calculation agreed with the matrix derivative to within $3\times10^{-10}$ in dimensionless energy on 3840 samples, including grazing incidence. The large residue terms cancel. The script uses extended precision where available and allows a larger tolerance on platforms where long double has only double precision.

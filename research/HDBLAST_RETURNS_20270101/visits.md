# How much comes back as heat after repeated visits?

[Study](README.md) · [Receiver and first visits](opacity.md) · [Reflections and grazing](optics.md) · [Numerical checks](visits.py)

The reciprocal receiver with direct hot drag recovers **10.345%** of its emitted comoving energy by the reference cut. Its first encounters alone recover 8.750%. Giving the hot line the same response time as the bulk line lowers recovery to **1.332%**, of which only 0.847 percentage points come from first encounters. These are fractions of the energy emitted by each receiver. The receivers differ in how much they emit.

## What enters the heat budget?

Use the emission measure $dC\,dW$ and total emitted comoving energy $M$ from [the boundary calculation](opacity.md). The bulk starts empty. A ray can reach the wall several times. Each time the fraction sent to the hot line is counted as heat, assuming local thermalization. The rest reflects specularly. The thermal emission law already counts independent quanta supplied by the hot line.

For a quantum launched at frequency $\omega_0$ in bulk length units, write $Z_j=R_a/R_j$ at contact $j$, with launch numbered 0. Use the [contact rapidities](optics.md) $d_j$ to evaluate

$$
 D_j=\frac{\cosh d_j}{\cosh d_0},\qquad
 \omega_j=\omega_0 D_j\frac{Z_j}{Z_0},\qquad
 q_j=\omega_j\tanh d_j,\qquad
 \alpha_j=\mathcal A(\omega_j,q_j).
$$

Tangential comoving momentum is conserved on the chord and at reflection. The comoving energy ratio $D_j$ therefore takes account of every previous reflection. The local frequency $\omega_j$ also includes the expansion redshift. Both arguments of the receiver transmission change on every flight.

Let $S_0=1$ and $S_j=\prod_{k=1}^j(1-\alpha_k)$. For each $j$ restrict the emission integral to rays with at least $j$ geometric hits by the cut. The incident, absorbed and normal pressure contributions are

$$
 dI_j=D_j S_{j-1}\,dC\,dW,\qquad
 dA_j=\alpha_j\,dI_j,\qquad
 dP_j=(2-\alpha_j)\tanh d_j\,dI_j.
$$

The factor $\mathcal A$ at emission is already in $dW$. The pressure counts the incoming and reflected normal momenta. Original emission pressure is separate. Summing $I_j$ counts repeated crossings by the same quantum. Only $\sum A_j$ is subtracted from $M$.

## Truncating the reflections

All entries below are divided by $M$. The heat and pressure columns add visits 1 through $n$. The last two columns bound the extra contributions from later visits within the ray model.

| Hot lag | $n$ | Heat | Return pressure | Extra heat at most | Extra pressure at most |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | .08749563 | .002212948 | .06070 | .001334 |
| 0 | 8 | .10337945 | .002596621 | .000260 | .00000423 |
| 0 | 128 | .10344567 | .002598788 | $6.97\times10^{-8}$ | $1.17\times10^{-9}$ |
| .00343 | 1 | .008470645 | .001363424 | .05927 | .001290 |
| .00343 | 8 | .01313593 | .002027755 | .001811 | .00003355 |
| .00343 | 128 | .01332130 | .002053438 | $5.74\times10^{-7}$ | $9.45\times10^{-9}$ |

On this trajectory $d_j$ is nonincreasing. Each survivor can supply at most its remaining comoving energy. For pressure, a perfect mirror maximizes all subsequent impulses on its path. The two upper bounds follow by integrating

$$
 S_nD_n,\qquad
 S_n\,\frac{\chi_n-\chi_c}{\cosh d_0}\frac{\sinh d_n}{d_n},
 \qquad \chi=\operatorname{asinh}H
$$

against the emission measure for rays reaching visit $n$. The pressure estimate uses the [sum of chord rapidity changes](optics.md). The bounds concern the omitted visits alone and use numerical quadrature.

In units of the opening comoving radiation energy, the net loss $M-\sum A_j$ is approximately **.01479734** with direct drag and **.00543681** with equal lags. The coefficients refer to the prescribed late trajectory with opening at 228 and cut at $H=.01$. Scaling the number of channels scales the coefficients at first order while keeping each channel's transmission law fixed. The calculation leaves out the associated change in the wall temperature, expansion and bulk spacetime. It assumes incoherent ray propagation and a locally stationary scattering law applied instantly at each contact. Short separations near grazing can challenge both the ray description and this treatment of the response time.

Run `python3 -IB visits.py` beside [optics.py](optics.py) and [opacity.py](opacity.py) with the same sibling studies. The code integrates separately over the cone reaching each visit. It uses the earlier Planck quadrature through $\omega_0/(T_0L)=50$. For visits 1–3, 4–15 and 16–128 the refined orders in launch time, arrival coordinate and thermal frequency are $(44,32,120)$, $(30,18,84)$ and $(24,14,72)$. An LSODA trajectory with coarser quadrature checks the Radau calculation through visit 64. Cumulative incident energy, heat and pressure at 64 agree within relative $10^{-6}$. The first visit also reproduces the independently integrated incident fraction and absorbed share of incident energy.

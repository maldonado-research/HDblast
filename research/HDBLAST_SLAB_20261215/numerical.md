# Reflection, transmission and the cutoff test

[Overview](README.md) · [Analytic limits](source.md) · [Calculation](scatter.py)

Use the fixed cell parameters from the [derivation](source.md) and length 9.7. The values below are stationary results at a single incoming energy. They illustrate which quantities to average against a normalized packet in the region where the outgoing limit has been proved.

## Results at 27% filling

Positive values are kinetic energy **lost by the source**, in percent of the initial mean donor energy. Negative values are gains. The four columns keep both reflected and transmitted outcomes. Here $E=K$, so each row uses a different source mass but the same nominal transit time.

| $K$ | A off | A on | B off | B on |
|---:|---:|---:|---:|---:|
| 1 | −4.7312 | −4.6153 | −4.8503 | −4.6730 |
| 16 | +0.4297 | −0.3453 | +0.1689 | +0.3868 |
| 16384 | +0.3918 | −0.3067 | +0.0951 | +0.3496 |

At 16384 the estimated filling thresholds in column order are 0.48071, 0.20102, 0.30215 and 0.44341. In the two-donor runs the largest reflected probability here is below $1.3\times10^{-9}$. At 1 the B-on reflected probability exceeds 58%. Selecting transmitted runs alone can change the ensemble substantially.

## How the program matches the waves

Truncate to 96 or 160 total levels, diagonalize the exterior chain and express the reflection operator in that eigenbasis. Use the original complex spin-flip amplitudes, restricting to one conserved spin and occupation parity sector. Let $U$ contain the interior eigenmodes in the exterior basis. Use the diagonal velocities in units of incoming velocity, $v=\sqrt{1-B_0/E}$ and $u=\sqrt{1-B_1/E}$ in their respective eigenbases. Take roots with nonnegative imaginary parts. Set $Z=\exp(2iL\sqrt{KE}\,u)$, evaluating the common carrier and the relative phase separately to avoid cancellation.

Inside the slab let $f,g$ be right- and left-moving coefficients referenced to the left and right faces respectively. This keeps closed-channel exponentials decaying over the interval. With incident vector $h$, continuity and derivative matching reduce to

$$
A f+B g=2h,\qquad B f+A g=0,\qquad A=vU+Uu,\qquad B=(vU-Uu)Z .
$$

Solve for $f\pm g$ and reconstruct reflected $r=U(f+Zg)-h$ and transmitted $t=U(Zf+g)$. Weight the squared amplitudes by $\operatorname{Re}v$ to obtain flux probabilities. The code checks derivative matching, total flux, the internal ledger and kinetic transfer calculated separately from the speeds. The largest matching, flux or ledger residual in a reference run was below $5\times10^{-14}$ and the kinetic comparison below $2\times10^{-12}$ in units of four. For the listed rows and further tests at $K=64,256,4096,2^{20}$ and both edges of the window at $K=16384$, the largest change in a direction-resolved probability or ledger mean divided by four was below $3\times10^{-10}$ on increasing the cutoff. Such agreement is a numerical diagnostic.

## A failed control at K = E = 5

For two donors in A with scattering off, the reflected probability changes from 0.017998 at 96 levels to 0.015233 at 160. Both finite calculations conserve flux with small residuals. They describe different reflecting boundaries. At this energy the [spectral argument](source.md) establishes a possible propagation channel along the internal coordinate with a localized source. A reflecting cutoff cannot represent its outgoing condition. We withhold an infinite-channel estimate here. The next test should impose an outgoing boundary in the internal direction and count that flux in addition to the two spatial directions.

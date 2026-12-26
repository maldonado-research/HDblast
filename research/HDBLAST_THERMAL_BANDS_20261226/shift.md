# A band separated from the radial mode

[Overview](README.md) · [Available modes](modes.md) · [Bounds and transport](shift.py) · [Independent calculation](shift_check.py)

Does the increase survive if the emitted spectrum has to come from a finite sphere? A continuum treatment near the normal can count angular channels that need not exist. For the gradual pair at $K=800$, $\delta=0$ and $0.004$, translate both angular intervals by $+10^{-8}$ in $q=\sin^3\theta$. Keep the same width, recompute the mean cosine and pressure, and leave the total emitted power unchanged. Block the monopole.

## Scales and power ceiling

Take the illustrative scale $X=R_{\rm AdS} T_{\rm ref}=10^6$, with $\epsilon\simeq2.86\times10^{-9}$ from the [normalization](ports.md). Treat normal frequencies as continuous. On $0\le s\le0.8$ the effective age is at most 0.75, so $\Sigma>0.064$ and $V/\Sigma<0.24$ by the [launch bounds](launch.md). Thus
$$
 D=eX\sqrt{U/\Sigma_{\rm ref}}>10^6,\qquad W=Dq^{1/3}>2000 .
$$
The outer edge stays below $0.001+0.00065+10^{-8}$, giving a cosine deficit below 0.0071. Concavity of the deficit as a function of $q$ means translating the interval can only lower the separate derivative bounds for changes in width and position. The same pressure, store and entropy demand bounds therefore hold on this interval. We make no cutoff-time estimate for the shifted pair.

For the full hemisphere include the monopole. In units of material temperature let $x$ be frequency. Relative to the continuum count, the full thermal power is
$$
 \frac{\int_0^\infty \frac{x}{\exp x-1}
       \sum_{1\le n\le\sqrt{1+(Dx)^2}} n^2\,dx}
 {D^3 I_4/3},\qquad I_k=k!\,\zeta(k+1).
$$
Integrate $t^2$ to the last index plus one to bound the sum by $(Dx+2)^3/3$. The fractional excess is at most
$$
 \frac{6I_3/D+12I_2/D^2+8I_1/D^3}{I_4}
 <\frac{6(12)/D+12(4)/D^2+8(2)/D^3}{24}<10^{-5}.
$$
Hence full power is below $4350(1+10^{-5})<4484$. Within the shifted band, the [finite harmonic construction](modes.md) instead gives a **lower** bound and a prescription for admitting exactly the continuous angular energy density at each instant, after integrating over frequency.

## Transport

| Method | Unsteered late mean | Steered late mean | Ratio |
|---|---:|---:|---:|
| Source labels | 8.68990362 × 10⁻⁷ | 9.18778398 × 10⁻⁷ | 1.05729412 |
| Retarded grid | 8.68990345 × 10⁻⁷ | 9.18778308 × 10⁻⁷ | 1.05729403 |

Both give a late increase of about 5.73% and smaller previous exposure and cumulative input. The tiny change in gain from translating the band is comparable to numerical uncertainties. These runs test persistence of the increase.

This is a finite harmonic **source** check followed by frequency-independent geometric ray propagation. It assumes independent ports, freely selectable transmission by degree and frequency, negligible response time, and a rotationally invariant occupation within each multiplet. A finite duration, discrete normal frequencies, greybody losses or wave interference could change both the available power and the timing. No device, wave solution or thermalization at the receiving wall follows from this construction.

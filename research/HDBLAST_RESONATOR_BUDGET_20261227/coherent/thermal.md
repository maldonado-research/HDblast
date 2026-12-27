# Can a delayed thermal copy supply enough interference?

[Study](../README.md) · [Coherent example](README.md) · [Prompt power bound](../resonator.md#how-much-direct-transmission-would-change-the-test) · [Rational checks](thermal.py)

**With a prompt contribution at most 4.008% of the net output, the passive resonator test needs real normalized field correlation above 0.465 in at least one branch at some point.** A simple delayed copy of the specified frozen thermal spectrum has correlation magnitude below 0.43 for every delay from 0.00008 through 0.00032. This tests a proposed source of coherence. It does not require all thermal light to be incoherent.

## A necessary correlation

Keep the [prompt-path assumptions](../resonator.md) on ages 0.10001 through 0.10401 with $\tau=.00016$. In each branch let $d_i$ be the direct output field and $z_i$ the resonant output field, with $D_i=\|d_i\|^2$ and $E_i=\|z_i\|^2$ in mean-square power normalization. Each combined output carries $J/2$. Suppose the interference obeys
$$
 \mathrm{Re}\langle d_i,z_i\rangle\le\gamma\sqrt{D_i E_i}
$$
in both branches throughout. This includes a vanishing field without dividing by zero. The parameter is a field correlation. It is different from fringe contrast when powers differ.

For $w_i=1,2$, $\mu=4.46$ choose $\lambda_1=.945057,\lambda_2=1.754122$. At $\gamma=.465$ both pairs obey
$$
 (w_i-\lambda_i)(\mu-\lambda_i)>\gamma^2\lambda_i^2,\quad
 0<\lambda_i<\min(w_i,\mu).
$$
Positivity of this quadratic form in $\sqrt{E_i},\sqrt{D_i}$ yields $w_iE_i+\mu D_i\ge\lambda_i J/2$. For $D_1+D_2\le rJ$, $r=.04008$, set $m=(\lambda_1+\lambda_2)/2-\mu r$. The inventory satisfies $B\ge\tau(mJ+L)$, with $L$ the backward leakage alone. At $a=1.867$ the weighted loading bound now gives
$$
 \frac{B(s_0)}{\tau J(s_0)}>
 m+\frac{1-r-(1.264-r)/a}{a-1}(1-10^{-8})>1.52188 .
$$
The pressure ceiling is 1.521875. Thus the proposed uniform correlation limit fails. The two constants are certificates for the specified model, with no claim of physical precision.

## A thermal delay test including the alternating bands

Compare replicas of one stationary thermal input, at a frozen source temperature $\Theta$. At each direction $q$ and in each [carrier class](../split/split.md), assume the two copies see the same retained spectrum, up to frequency-independent amplitudes and a relative phase linear in frequency with delay $\Delta$. Allow any constant phase. There is no additional frequency selection inside the class. This applies to either lower cutoff, 136000 or 680000. A common rescaling within a class cancels from its normalized correlation.

Use $h=(1.8\Theta q^{1/3})^{-1}<.0005$, $x_n=h\sqrt{n^2-1}$ and $F_k(x)=x^k/(\exp x-1)$. With independent thermal modes the complex degree of coherence, up to phase, is
$$
 g(\Delta)=\frac{h\sum_{n\ge2} a_n e^{i\beta x_n}}{h\sum_{n\ge2}a_n},\quad
 \beta=\Theta\Delta,\quad
 a_n=\mathbf1_{\rm retained}(x_n)[F_4(x_n)+h^2 F_2(x_n)] .
$$
The weight follows exactly from $h^3n^2x_n^2/(\exp x_n-1)$ including spherical multiplicity. The [cutoff calculation](../switch/cutoff.md) gives denominator above $(.4745-.25/24)24.88>11.5$.

1. Put $z=\beta h=\Delta/(1.8q^{1/3})$. For $q\ge10^{-8}$ and the stated delay range, $0<z<.083$. Replacing $x_n$ just in the phase by $nh$ costs less than $.268z$ in normalized amplitude, since $n-\sqrt{n^2-1}\le2-\sqrt3$.
2. The unmasked function $F_4+h^2F_2$ has integral below 25.126 and total variation below 13 by the earlier unimodal bounds. The mask selects one interval per period $2d$, $d=80000/\Theta$. Each selected block adds at most twice the maximum on its period to the variation. The sum of these maxima is at most the integral divided by $2d$ plus the total variation. Thus the sequence $a_n$ extended by zeros has variation below $39+25.126/d$. This includes the ends of the finite band.
3. Multiply the equally spaced phase sum by $1-e^{iz}$ and telescope. Its magnitude is bounded by the sequence variation divided by $2\sin(z/2)$. Since $z/(2\sin(z/2))<1.001$, the result is
$$
 |g(\Delta)|<.268(.083)+
 \frac{1.001}{11.5\,\Delta}\left(\frac{39}{680000}+\frac{25.126}{80000}\right).
$$
This is below .43 throughout and below .225 from .00016 through .00032. Summing over orthogonal direction labels preserves the first bound by Cauchy–Schwarz. Consequently these copies cannot meet the resonator's necessary correlation under the small prompt cap.

**Scope.** An energy lifetime does not fix a field delay. A resonator normally superposes many times. Its actual complex transfer function, spectral filtering, delay much shorter than the lifetime, correlated frequency mixing or nonstationary preparation could invalidate this replica model. The [matched through-lines](../paths/paths.md) do not require resonant cancellation and are outside the exclusion. The next test should compute the unequal-time thermal covariance with an actual coupled-mode response and account for the power rejected by any spectral narrowing.

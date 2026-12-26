# Equal steering spectra with different arrival histories

[Overview](README.md) · [Exact checks](phase.py) · [Retarded grid](grid.md) · [Steering costs](actuator.md)

**Which information does a power spectrum discard?** Take the same dimensionless command shape $h$, the same amplitude $\delta=0.004$ and the same unsteered control. Apply one of two causal sets of delays to the command. Allow a common response time $\tau$ for steering. The full steering signals have identical Fourier magnitudes, yet in the simulation their late flux changes have opposite signs. Passive spectral selection and the material model are [separate assumptions](source.md).

## What matches exactly

Let $h_\tau$ be the solution of $\tau h_\tau'+h_\tau=h$ with zero prehistory. Use $h_0=h$. For spacing $b_d>0$, set
$$
 a_A(s)=\frac{\delta}{4}\big[h_\tau(s)+3h_\tau(s-2b_d)\big],\qquad
 a_B(s)=\frac{\delta}{4}\big[3h_\tau(s-b_d)+h_\tau(s-3b_d)\big].
$$
Both responses are nonnegative causal averages. In the time Fourier transform with weight $e^{-i\omega s}$, set $z_d=e^{-i\omega b_d}$. The two multipliers on $\delta\widehat h/(1+i\omega\tau)$ are
$$
 A(z_d)=(1+3z_d^2)/4,\qquad
 B(z_d)=(3z_d+z_d^3)/4=z_d^3\overline{A(z_d)}.
$$
Their squared magnitudes both equal $(10+6\cos(2\omega b_d))/16$. The histories have equal autocorrelations, equal integrals and equal full-time integrals of squared derivatives. The common command has positive area. The **delay kernels** including exponential relaxation have
$$
 \mu=3b_d/2+\tau,\qquad \sigma^2=3b_d^2/4+\tau^2 .
$$
These are moments of normalized nonnegative kernels. Normalizing the output signals to unit area adds the same command mean and variance to each. The histories cannot be translations of one another since they have equal mean time and are distinct.

A third moment gives a discriminator. The central third moments of the two delay kernels are
$$
 m_{3,A}=2\tau^3-\tfrac34 b_d^3,\qquad m_{3,B}=2\tau^3+\tfrac34 b_d^3.
$$
This follows by summing the centered cubes at each delay and using additivity for independent, centered delay increments. At $b_d=0.06$ and $\tau=0.005$ the values are $-0.00016175$ and $+0.00016225$ in cubic emitter-time units. Given a measurement of the control, subtracting the known command's third central moment after area normalization would distinguish these two mechanisms. This is a source-side diagnostic. Deducing it from a remote flux measurement would be a separate inverse problem.

More generally, for odd $n\ge3$ put probability $\binom{n}{j}/2^{n-1}$ on delays $j b_d$ of even parity for one kernel and odd parity for the other. They are reversed, hence have equal Fourier magnitudes. Their polynomial difference is $(1-z_d)^n/2^{n-1}$. Its zero of order $n$ at 1 makes all moments through order $n-1$ agree. This is an application of the finite-difference identity and Fourier reversal. Only the $n=3$ pair is used for the comparisons here. No numerical reversal is inferred for every order.

## Full histories and finite windows

The equality concerns $a(s)$, the control before the nonlinear angular map. It gives no equality of the photon frequency spectra, band pressures, angular moments or received flux spectra. In particular, $a$ enters the inner edge as $10^{-8}+[a(2-a)]^{3/2}$. The cooling source also changes the band width over time. Gravity, redshift and absorption act on the resulting streams, with the wall sampling two fixed intervals.

At $b_d=0.06$ the mean kernel delay for $\tau=0.005$ is 0.095 and the variance is 0.002725. The last copy of $h$ for B starts at 0.70. The closing wall event samples labels below 0.688. Thus that copy is too late for this comparison. The full-time identities use the mathematical continuation of the control beyond the tested source interval. A rectangular cut at age 0.8 generally destroys the Fourier equality.

| Spacing | Relaxation time | A late change | B late change |
|---:|---:|---:|---:|
| 0.06 | 0 | +0.5453% | −3.1160% |
| 0.06 | 0.005 | +0.5566% | −3.4745% |
| 0.06 | 0.010 | +0.5133% | −3.4812% |
| 0.06 | 0.020 | +0.3443% | −3.0507% |
| 0.0237 | 0 | −0.0610% | +0.0447% |

The last row checks the finite source interval. With zero relaxation and spacing 0.0237 both controls finish by $0.697+3(0.0237)=0.7681$. Both now have exactly equal Fourier magnitudes even when restricted to $[0,0.8]$. All four command starts precede the sampled closing labels. Parts of the histories still arrive after the chosen exposures. The roles of A and B reverse. Spacings were selected after a numerical search for sign changes. These are examples, with no statistical significance or universal sign attached to a phase.

## Work in the matched pair

Feed the weighted delays of $\delta h$ as the drive $m$ to the [overdamped coordinate](actuator.md). The bounds on $|m|,|m'|$ and therefore on instantaneous dissipation still apply. The controller generating the delayed copies is assumed ideal. For nonzero $\tau$ the work associated with the steering coordinate over its complete motion, starting and ending relaxed, is
$$
 \int_{\mathbb R} k m a'\,ds=k\tau\int_{\mathbb R}(a')^2ds
 =\frac{k\tau}{2\pi}\int_{\mathbb R}\omega^2|\widehat a|^2d\omega.
$$
It is equal for A and B by Parseval. With $k=0.4$, spacing 0.06 and $\tau=0.005$, a separate RK4 calculation gives $7.58521\times10^{-7}$ in work per unit emitter area for both. Through age 0.8 the drag heat is $7.46195\times10^{-7}$ for A and $7.12584\times10^{-7}$ for B. Full-time work equivalence does not extend to arbitrary subintervals or include the cost of programming, delaying or transmitting modes.

Run **python3 -IB phase.py** for rational moment and correlation checks and the two work quadratures. [Transport](transport.md) and [grid checks](grid.md) give the two numerical methods for the table.

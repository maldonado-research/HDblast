# Does retaining heat also protect the field from thermal noise?

**Most of one source of force noise still reaches the mechanical line in this stationary calculation.** At $\Theta=112$, with filter time $d=.035$, the power escaping to the bulk is only 0.0560% of one open thermal channel. Yet the dump supplies 99.83% of a reference local force variance and 72.33% of a reference variance for a spatially uniform input. The distinction matters for a homogeneous background.

These are **ratios to a fully reflected hot dump** with identical mechanical lag and temperature. They compare the thermal part of one driving force while the endpoint is held fixed. Neither number measures how much the moving field fluctuates or the fraction of energy deposited.

## Follow the reflected wave

On the [stationary patch](filter.md), let the dump supply independent thermal inputs $n$ and set the incoming bulk fluctuation to zero. Restrict attention to propagating bulk modes. The filter reflects the fraction $1-\mathcal A$ of each incident power back into the circulator. The circulator sends it to the mechanical spring. Hold $v=0$, keep $\tau=.00343$ and take the matched mechanical line to have the same impedance for all tangential momenta. Then the squared force transfer from the dump is

$$
 4\gamma B(\omega)\left[1-\mathcal A(a,d\omega)\right],\qquad
 B(\omega)=\frac1{1+\tau^2\omega^2}.
$$

In the reference, the filter reflects all the incident power back to the junction. The corresponding transfer is $4\gamma B$. Phase drops out of this comparison for uncorrelated modes and no feedback from the dump. We use thermal excess above vacuum. Ignore other noise sources including the independent hot drag. This comparison is a diagnostic of the mean model's omissions.

## Local variance summed over propagating modes

For the same [thermal flux measure](filter.md), the fraction is
$$
 \eta_{\rm loc}=1-\frac{\int B\mathcal A\,d\mu}{\int B\,d\mu}.
$$
The flux amplitudes are normalized so their mean squares give power. Thus the same measure weights the independent force variances at a point, restricted to those channels. This does not include modes beyond the bulk propagation threshold.

For $d\ge.035$ and $\Theta\ge111$, **$\eta_{\rm loc}>.995$**. To see this, the second moment of $u=\omega/\Theta$ is $30\zeta(7)/\zeta(5)<30$. Convexity of $1/(1+x)$, $B\le1$ and the [thermal tail bound](bound.md) give

$$
 1-\eta_{\rm loc}\le
 (1+30\tau^2\Theta^2)
 \frac{1/4+\pi\log(1+d\Theta)}{24\zeta(5)(d\Theta)^4}.
$$

This upper bound decreases with $d$ and with $\Theta$. Their logarithmic derivatives acting on the numerator yield slopes below 1 and 3 respectively. At the lower endpoints it is below .00497 using $\zeta(5)>1+2^{-5}$ and $\log(4.885)<1.587$.

The temperature condition follows throughout the late interval of [bound.md](bound.md) even at $M=2$. Indeed $2r\ge E-V_*-E^2/4$. The right side increases for $.0001\le E<.017$. Evaluating at the lower endpoint gives $\Theta>111$. This applies to the stated stationary diagnostic at those temperatures. The emission multiplier is a bound on mean loss and makes no prescription for changing the noise spectrum.

## The spatially uniform mode has a different spectrum

For one fixed tangential momentum zero, use one matched one-dimensional channel at $a=1$. The thermal power per frequency is proportional to $\omega/(e^{\omega/\Theta}-1)$. The three-dimensional transverse phase volume that supplied three extra powers of frequency is absent. This is a flat, stationary model for a uniform component. A finite curved shell needs its own mode normalization and discrete spectrum.

Set $x=d\omega$, $b=\tau/d$, $h(y)=y/(e^y-1)$ and $R(x)=x^4/(4+x^4)$. With $d\nu=dx/(1+b^2x^2)$ on $x>0$,
$$
 \eta_0=\frac{\int R(x)h(x/(d\Theta))\,d\nu}{\int h(x/(d\Theta))\,d\nu}
 <\frac{1+b}{1+2b+2b^2}.
$$
Indeed $R$ increases and $h$ decreases, so their covariance under normalized $\nu$ is negative. The upper limit is the mean of $R$ under $\nu$ and is approached as $\Theta$ grows by dominated convergence. For a direct integration use
$$
 \frac{4}{(4+x^4)(1+b^2x^2)}=\frac{4}{1+4b^4}
 \left(\frac{1-b^2x^2}{4+x^4}+\frac{b^4}{1+b^2x^2}\right).
$$
Integrating $1/(4+x^4)$ and $x^2/(4+x^4)$ gives $\pi/8$ and $\pi/4$ respectively. For $d=.035$ the upper limit is 0.9035491 rounded upward. The finite-temperature ratio increases with temperature because the ratio of the hotter to cooler weights increases with $x$. This follows from the increase of $y/(1-e^{-y})$.

| $\Theta$ | Bulk power fraction | $\eta_{\rm loc}$ | $\eta_0$ |
|---:|---:|---:|---:|
| 112 | .00056042 | .998339 | .723263 |
| 200 | .00007558 | .999549 | .794243 |
| 400 | .00000634 | .999895 | .842923 |

[screen.py](screen.py) checks the table with two quadratures and the high-temperature limit with an infinite-interval integral. [bound.py](bound.py) checks the strict local bound using rational arithmetic. None of this establishes that force fluctuations are large in absolute terms. For example, projecting onto the average over a large volume can suppress the absolute uniform variance even when the variance ratio is large.

**Next measurement in the model.** Compute the absolute two-time force correlation for the expanding shell, including the returning wave phase, angular modes, drag fluctuations and the bath correlation time. Drive the field with that correlation and the corresponding dissipative response. Test the spread of accelerated duration and opening radius against the [length interval](ruler.md). Retention alone cannot substitute for this calculation.

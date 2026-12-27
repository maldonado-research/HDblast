# Independent checks of the resonator limits

[Study](../README.md) · [Assumptions and inequalities](../resonator.md) · [Numerical script](check.py)

Run **python3 -IB check.py** with NumPy and SciPy. These floating-point tests use the model parameters and the conservative constants in the analytical test. The script imports no project code. The rigorous inequalities are checked separately in [resonator.py](../resonator.py).

## Pressure, loading and thermal capacity

* Integrating the source density from zero age with DOP853, then integrating the angular deficit by adaptive quadrature, gives unsmoothed pressure ceilings $B/J$ of 0.000243476707 at age 0.10001 and 0.000243741358 at age 0.10051. These are pointwise checks. The analytical bounds also cover smoothing and the intervals between samples.
* Numerically maximizing the finite-interval Young estimate over weights between 1.0001 and 30 gives a weight near 1.84166 and an extra inventory of 0.372671 in units of $\tau J$. With the conservative pressure ceiling 0.0002435, the implied passive lifetime ceiling is about 0.000130028. Repeating the optimization for shorter lifetimes 0.00014, 0.00015 and 0.00016 gives lower estimates of 13.94%, 33.37% and 68.93% for peak drive power relative to output. At 0.00016 the short-interval lower estimate for net drive energy is 66.63% of emitted energy.
* At the first age use the **unsmoothed** power and maximum cone angle and the assumed thermal covariance envelope at $T=1.41\times10^6$. Sum the oscillator capacity directly with multiplicity $n^2$, ending at $\lceil 40W\rceil$ and $\lceil 60W\rceil$, where $W=1.8T q_{\max}^{1/3}$. Both sums give about $5.10205\times10^{-6}$ in $B/J$ per unit of the uniform mode cap. Dividing the passive inventory requirement at $\tau=0.00010$ by that estimate gives 36.70, rounding up to 37. This tests the count under the stated covariance assumptions. Sufficiency remains open.

## Interference on the return port

Use two independent resonators in a rotating frame, with time in units of $\tau$, free energy lifetimes $T_i=1,2$ and empty initial states. Drive them on resonance with constant complex amplitudes $x_i$ of powers 0.625 each and phases 0.6 and $-0.8$ radians. Define $r=(1-\sqrt{1-1/1.25})/2$. For each resonator let

$$
 b_i'=\sqrt{r/T_i}\,x_i-b_i/(2T_i),\qquad
 R_i=|x_i-\sqrt{r/T_i}\,b_i|^2,\qquad
 J_i=(1-r)|b_i|^2/T_i .
$$

Interference on the return port gives the exact identity $(|b_i|^2)'=|x_i|^2-R_i-J_i$. Over 401 samples through time 100, the numerical integral of the net power and the summed inventory agree within $10^{-9}$ in these units. At steady state the summed output is 1 and the return power is 0.25. The inventory ratio $B/(\tau J)=1.5/(1-r)\simeq2.073$ exceeds the necessary passive lower bound. This deterministic example tests the interference sign and power balance. It uses an ideal constant drive and does not simulate the thermal shell launch.

# How much entropy can the source actually lose?

[Overview](README.md) · [Numerical checks](modes.py) · [Source model](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md) · [Earlier ideal channels](../HDBLAST_SOURCE_PRESSURE_20261219/channels.md)

Diluting thermal radiation makes the outgoing entropy per energy larger. That extra entropy can be tied up in correlations. At 10% transmission the outgoing beam carries 5.50 units of entropy times temperature per unit energy, yet the source can lose at most 1.032 in the same units in the model below. Frequency selection has a different effect. **Opening the lowest frequencies fully gives the largest local entropy allowance at fixed outward power** for these ports.

## A specific local model

Use the rest frame and proper area of one stationary emitter. Its total density and pressure are $\Sigma=U+V$ and $p_e=U-V$. The stiff thermal component has $dU=T\,dS$ at fixed area and $TS=2U$. The internal store $V$ carries negligible entropy. With net outgoing power $J=-\Sigma'$ per area, primes denoting emitter proper time,
$$
 T S'=-J-V'.
$$
We add microscopic assumptions for this test.

* During each short interval the source supplies independent thermal bosonic inputs at its current temperature $T$ and zero chemical potential. They are initially uncorrelated with the remaining source. Incoming external ports are independent vacuum. The calculation assumes enough scale separation to use stationary currents within each interval.
* An energy-preserving, frequency-preserving beam splitter mixes each thermal input and its vacuum partner. Any change of setting between intervals is idealized as free of additional work, entropy or particle creation. One output escapes. The source can use the entire other output locally and has no later access to the escaping mode.
* The remaining operations are local. An ideal work store transports energy without entropy. Controls return to their starting state without retaining records or correlations. There is no additional sink of entropy. The source returns to local thermal equilibrium. A passive filter by itself provides no apparatus for storing reversible work.

With $x=\hbar\omega/(k_B T)$, mean occupation $n=1/(e^x-1)$ and intensity transmission $0\le\tau\le1$, the two output means are $\tau n$ and $(1-\tau)n$. Each reduced state is geometric. The thermal photon-number generating function $1/[1+n(1-z)]$ under binomial splitting replaces $z$ by $1-\tau+\tau z$ for the escaping marginal. The joint output generally has correlations.

Write $s(n)=(1+n)\log(1+n)-n\log n$ in units of $k_B$, with $s(0)=0$. The escaping entropy and the entropy removed from the accessible source at splitting are respectively
$$
 s_{\rm out}=s(\tau n),\qquad s_{\rm loc}=s(n)-s((1-\tau)n).
$$
Indeed the reduced source replaces a factor of entropy $s(n)$ by one of entropy $s((1-\tau)n)$. Subsequent local unitary evolution preserves its total von Neumann entropy. Any coarse graining to a thermal description or irreversible relaxation can only increase the entropy assigned at the end. The difference
$$
 s_{\rm out}-s_{\rm loc}=s(\tau n)+s((1-\tau)n)-s(n)\ge0
$$
is exactly the output mutual information, since the two-port unitary preserves their joint entropy. The local inequality therefore strengthens the outgoing entropy test. It remains a statement about the assumed accessible system. Correlated inputs, a noncyclic control, additional entropy currents or external access to the beam require a new balance.

For $N$ independent one-dimensional channels per proper area, use the forward mode rate $d\omega/(2\pi)$ per channel, as in [Nation, Blencowe and Nori, section 3](https://arxiv.org/html/1009.3974#S3). For channel-dependent transmissions evaluate each integrand per channel first, then average the integrand over channels. Entropy is nonlinear in transmission. Set $H_0=\pi^2/6$. The full thermal power per area and the transmitted fraction are
$$
 F=\frac{N k_B^2 T^2}{2\pi\hbar} H_0,\qquad
 \rho=\frac{J}{F}=\frac{1}{H_0}\int_0^\infty x n\,\tau\,dx .
$$
For either entropy define $Tj_i=F\int s_i\,dx/H_0$, $C_i=Tj_i/J$ at $J>0$. The local test gives
$$
 S'\ge-j_{\rm loc},\qquad V'\le T j_{\rm loc}-J=J(C_{\rm loc}-1).
$$
For a single mode the available work in units of $k_B T$ is at most $s(n)-s(m)-x(n-m)$ for $m=(1-\tau)n$. This equals the relative entropy of the geometric distribution of mean $m$ with respect to the equilibrium distribution of mean $n$, by substitution. Thus simple rethermalization can dissipate precisely the resource that an ideal converter would need.

For normal massless streams the escaping momentum flux is $J/c$. The local outward recoil on the filter from reflection is $2(F-J)/c$, while emission and reabsorption give inward impulses per time and area $F/c$ and $(F-J)/c$. The net recoil is inward with magnitude $J/c$. The returning ports are internal to this idealized layer. Reflection inside the gap, finite flight times or stresses of a physical filter could change the junction. The radial stress calculation does not establish mechanical stability.

## Gray transmission

For transmission independent of frequency, put $A(t)=\int_0^\infty s(t n)\,dx$. Then $A(0)=0$, $A(1)=2H_0$ and
$$
 A(t)=t\left(H_0+\tfrac12\log^2 t\right)+H_0-(1-t)\operatorname{Li}_2(1-t) .
$$
Here $\operatorname{Li}_2(z)=\sum_{k\ge1}z^k/k^2$ on the unit interval. For example, differentiating twice inside the integral with $v=e^x-1$ gives
$$
 A''(t)=-\frac1t\int_0^\infty\frac{dv}{(t+v)(1+v)}
 =-\frac{\log t}{t(t-1)} .
$$
The displayed formula has that derivative and the required endpoint values. The continuous second derivative at 1 is $-1$. The resulting ratios are
$$
 C_{\rm out}=\frac{A(\tau)}{H_0\tau},\qquad
 C_{\rm loc}=\frac{2H_0-A(1-\tau)}{H_0\tau}.
$$
Concavity and $A'(1)=H_0$ imply $1\le C_{\rm loc}\le 2\le C_{\rm out}$. Gray mixtures across ports obey the same inequalities by power weighting. Gray attenuation therefore cannot overcome the [earlier 3.29% gain ceiling](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md), even when the attenuation varies in time and the pressure rate is unrestricted.

| Transmission | Outgoing ratio | Local ratio | Mutual information times temperature per energy |
|---:|---:|---:|---:|
| 1.00 | 2.00000 | 2.00000 | 0 |
| 0.50 | 2.79208 | 1.20792 | 1.58416 |
| 0.20 | 4.17377 | 1.06773 | 3.10603 |
| 0.10 | 5.50040 | 1.03202 | 4.46838 |
| 0.01 | 11.83526 | 1.00305 | 10.83220 |

## Optimizing the spectrum

Concavity of $s$ gives $s_{\rm loc}\le\tau s(n)$, with equality at fully closed or fully open ports. Thus for each unit of transmitted energy the available local entropy times temperature is bounded by
$$
 R(x)=\frac{s(n)}{xn}=1+\frac{-\log(1-e^{-x})}{xn}.
$$
This is strictly decreasing. In fact $R(x)-1=\int_1^\infty n(xy)/n(x)\,dy$. Each integrand decreases for $y>1$ since $z/(1-e^{-z})$ increases. At fixed power, filling all frequencies up to a cutoff $a$ therefore maximizes the weighted sum. Explicitly the product
$$
 [\tau(x)-\mathbf 1_{x<a}][R(x)-R(a)]\,xn
$$
is nonpositive pointwise and its integral is the difference of the linear upper estimates for equal power. The sharp spectral selector also attains the linear estimate, since it uses only the two endpoints of transmission. Its port mutual information vanishes.

Put $y=1-e^{-a}$. The maximum storage rate from this entropy test is
$$
 \begin{aligned}
 \rho(a)&=\frac1{H_0}\int_0^a\frac{x}{e^x-1}\,dx
          =\frac{\operatorname{Li}_2(y)}{H_0},\\
 \Psi(\rho(a))&=\frac1{H_0}\int_0^a-\log(1-e^{-x})\,dx
      =1-\frac{\operatorname{Li}_2(e^{-a})}{H_0}
      =\rho(a)-\frac{a\log y}{H_0},\\
 V'&\le W(J,F)=F\Psi(J/F),\qquad
 C_{\rm loc}\le 1+\Psi(\rho)/\rho .
 \end{aligned}
$$
The first identity follows by the substitution $y=1-e^{-x}$, the second by integration by parts. The derivative $\Psi'(\rho)=R(a)-1$ is positive and decreasing. Hence $\Psi$ is concave with endpoints 0 and 1. The rate $W$ increases in both $J$ and $F$, since $\Psi-\rho\Psi'\ge0$. At low utilization, $\Psi(\rho)/\rho=1-\log(H_0\rho)+o(1)$. The entropy per energy grows while the absolute storage rate tends to zero at fixed capacity.

Write $K=F_*/J_*$ at the common return. For fixed $N$, $F=K J_* (T/T_*)^2=K J_*(\Sigma-V)/\Sigma_*$. This connects the spectrum to the shell calculation without assigning a physical temperature or a channel count to the dimensionless example. There is a necessary capacity condition $J\le F$ on each ray. The local spectral optimum leaves open how the material would convert returning modes into stored energy. With passive heat exchange only and no conversion, $V$ remains zero and none of the delayed gain follows.

## Two distinct exclusion tests

In the earlier example a mean flux gain of 5.6824% requires an entropy allowance reaching at least about $C_0=4.137968$ somewhere before opening, even in the absence of a pressure rate limit. The following numerical inversions refer to this same model.

* **Low-frequency gap.** If all transmitting frequencies satisfy $\hbar\omega/(k_B T)\ge x_{\min}$, then $C_{\rm loc}\le R(x_{\min})$ on that ray. The solution of $R(x)=C_0$ is about **0.0478512**. A uniform lower cutoff above this critical value throughout preparation excludes the target for any channel count. Since $T\le T_*$, a fixed physical gap can be tested using $T_*$.
* **Capacity at a specified ray.** Solving $1+\Psi(\rho)/\rho=C_0$ gives $a\simeq0.135364$ and $\rho\simeq0.079549$. Thus the full thermal capacity must be at least about **12.57 times the power** on rays needing this ratio, or approach that factor in a limiting sequence. This is a local ratio $F/J$. It generally differs from the initial normalization $K$ because the power and temperature change.

The ideal spectrum extends down to zero frequency. Very soft modes can have wavelengths or response times comparable to the entire setup. A finite pulse, a dispersive medium or a cavity can invalidate the assumed continuum of independent instantaneous ports. Applying the exclusion tests to a physical source requires an explicit frequency range, coupling, transport of radial momentum, entropy balance and pressure law.

Run **python3 -IB modes.py** with the standard library. It checks the gray-channel integrals and spectral cutoffs by direct quadrature, the relative entropy identity against geometric distributions and the selector against discrete spectra. The tests use floating point. The numerical cutoffs inherit the numerical uncertainty of the earlier exposure target.

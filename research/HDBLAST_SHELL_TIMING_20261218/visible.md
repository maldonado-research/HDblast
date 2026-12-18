# When the most radiation gives less visible energy

[Timing proof](timing.md) · [Numerical replay](visible.py) · [Independent bounds](visible_bound.md)

For the same initial mass budget, a pulse at radius 4 leaves the greatest total radiation density at radius 6 in the reference model. Yet an arrival at radius 2.265 leaves **about 2.47 times as much visible energy** at that same final size under one explicit conversion law. The earlier pulse allows more time for conversion. This example tests a possible inference from the gravitational calculation. The rates and channels are hypothetical.

## What is prepared

Retain $a_0=2,\ V=1/8,\ B=9/8,\ \mu_0=8,\ R_0=0$. Consider just one perfectly absorbed radial null pulse at $b\in[2,6]$ in the thin limit. At absorption all the radiation enters a hidden state. The visible state starts empty. Assume equal kinematic energy for two massless labels, fixed comoving momenta and radiation pressure in either state. Conversion changes the label but conserves the combined radiation. It therefore leaves the post-pulse expansion history at each $b$ unchanged.

The comoving energy variable $Y$ and the conformal time available before radius 6 are
$$
 Y(b)=\frac{4}{B+\sqrt{B^2-1-b^{-2}+8/b^4}},\qquad
 \eta(b)=\int_{1/6}^{1/b}\frac{ds}{\sqrt{(B+Y(b)s^4)^2-1-s^2}} .
$$
This follows from $R=Y/a^4$, $\mu=0$, $s=1/a$ and $d\eta=dt/a$ in proper time $t$. The square root includes the transferred energy and the closed geometry. As a result, changing the arrival radius also changes the clock.

## Reversible transfer and loss of phase

Let $\varrho$ be a trace-one density matrix in the order hidden, visible. Use $z=\varrho_{hh}-\varrho_{vv}$ and $y=\operatorname{Tr}(\varrho\sigma_y)$. Per unit conformal time impose a coherent generator $\omega\sigma_x/2$, symmetric incoherent jumps $\sqrt\gamma\,|v\rangle\langle h|$ and $\sqrt\gamma\,|h\rangle\langle v|$, and elastic phase noise $\sqrt{\delta/2}\,\sigma_z$. Each jump operator $L$ contributes $L\varrho L^\dagger-\{L^\dagger L,\varrho\}/2$. This is an ideal, unital two-level model. It parametrizes scattering as loss of phase without momentum redistribution. The rates per proper time scale as $1/a$. The mean $\sigma_x$ stays zero. Interaction energy and a nondegenerate dispersion are excluded from the radiation accounting.

The exact equations, with prime denoting $d/d\eta$, are
$$
 z'=\omega y-2\gamma z,\qquad
 y'=-\omega z-(\gamma+\delta)y,\qquad (z,y)(0)=(1,0).
$$
The visible fraction $p=(1-z)/2$ gains $\gamma(1-p)$ and loses $\gamma p$ through the reverse reaction, plus the signed term $-\omega y/2$. Removing the inverse term would change the late state. For $\delta=\gamma$ the answer reduces to
$$
 p(\eta)=\frac{1-e^{-2\gamma\eta}\cos(\omega\eta)}2,\qquad
 R_{\rm vis}(6;b)=Y(b)\,p(\eta(b))/6^4 .
$$
With positive $\gamma=\delta$, the oscillation amplitude falls as $e^{-2\gamma\eta}$. The available time can be short even with unlimited future expansion. For $a\ge b$, $H\ge\sqrt{B^2-1-b^{-2}}$, so $\eta_\infty\le1/[b\sqrt{B^2-1-b^{-2}}]$. Oscillation through $p=1/2$ need not imply relaxation. In particular the magnitude of the Bloch vector is $e^{-2\gamma\eta}$ in this example.

## A criterion independent of the rate choices

At the interior optimum $b=4$ of total radiation, $Y'(4)=0$ where the derivative here is with respect to arrival radius. Differentiating the clock gives $\eta'(4)=-1/[4^2 H_{\rm after}(4)]<0$. For **any** conversion law depending differentiably only on this elapsed clock,
$$
 \frac{d R_{\rm vis}}{db}\bigg|_4
 =-\frac{Y(4)}{6^4\,4^2 H_{\rm after}(4)}
   \frac{dp}{d\eta}\bigg|_{\eta(4)}.
$$
If conversion is still increasing, advancing the arrival by a sufficiently small amount increases visible energy at first order while costing total radiation only at second order. If the visible fraction is decreasing, a delay helps locally. A constant fraction leaves the original optimum unchanged. Additional direct dependence on $b$ or the incoming spectrum can alter the criterion.

## A numerical example

The following choices use $\gamma=\delta=1$ and $\omega=4$ in normalized conformal units. Compare one pulse at a time.

| Arrival radius | Conformal time | Visible fraction | Visible density at 6 |
|---:|---:|---:|---:|
| 2 | 0.684611 | 0.616959 | 0.001033164 |
| 2.265 | 0.572520 | 0.604826 | 0.001074637 |
| 4 | 0.172649 | 0.227109 | 0.000435613 |
| 6 | 0 | 0 | 0 |

At 2.265, the forward, reverse and coherent terms contribute approximately $+0.853565$, $-0.464774$ and $+1.003938$ to the final comoving visible energy. Increasing the pure dephasing rate to 17 at the same arrival reduces the visible fraction to 0.40720. With incoherent conversion alone it is 0.34089. With only phase noise it stays zero. The distinct [interval check](visible_bound.md) places the unique maximum for this single-pulse law at $2.26522182557<b_*<2.26522182559$. This precision describes the mathematical model and does not represent physical uncertainty. The [extension to split arrivals](histories.md) proves the same optimum for arbitrary nonnegative deposits under linear superposition and perfect absorption.

Run **python3 -I -B visible.py**. The script compares a closed matrix exponential and quadrature with a direct integration of the expanding physical densities, $H$, coherence and both transfer directions in $\log a$. The 24 cases include the critically damped and overdamped regimes. At 512 and 1,024 steps the largest observed absolute visible-density discrepancy was below $2\times10^{-12}$. These are numerical consistency tests.

An initially empty visible label is weaker than an initially absent thermal plasma. This calculation assumes the preparation of hidden radiation and an effective environment for the jumps. It does not compute particle production from a scalar vacuum, the collision kernel of a real species, spectral equilibration, entropy production in the environment or a temperature. See [de Salas and Pastor](https://arxiv.org/abs/1606.06986) for a momentum-dependent early-universe treatment of oscillations and collisions. The project’s [earlier many-species calculation](https://github.com/maldonado-research/HDblast/tree/fd352f8cd7a4654dcac07f0f0f927424738a8162/research/HDBLAST_MIXING_BOUND_20261215) uses different masses, occupations and channels. None of its numerical rates was imported.

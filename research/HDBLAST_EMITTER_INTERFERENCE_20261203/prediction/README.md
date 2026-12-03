# Which pulse properties does the stored energy determine?

Consider the same two oscillations used in the preceding source study. At release they have zero velocity. Write their displacements as $\omega_i q_i(0)=\sqrt{2rU_0}\,d_i$, with $d_1^2+d_2^2=1$. The initial energy in each oscillation is $U_0d_i^2$. Flipping the sign of $d_2$ changes how the two electric currents add at the emitting surface, and preserves the energy of each mode. We used this geometry to choose five initial states before comparing their moving-shell trajectories. [Initial preparations and live stopping conditions](../runs/) · [Preceding source calibration](../../HDBLAST_POLARIZATION_EMITTER_20261203/)

## An exact signed-area relation on the moving source

Let $I$ be the wave sent toward the shell at the emitter and let $\sigma$ be the emitting surface's proper time. The boundary law gives $I=-\sum_i g_i p_i/(2r)$ and $dq_i/d\sigma=rp_i$. Multiplying the wave by $r^2$ and integrating gives

$$
\int_0^\sigma r^2 I\,d\sigma'
=\tfrac12\sum_i g_i [q_i(0)-q_i(\sigma)] .
$$

This endpoint identity holds as the source radius moves and radiation returns. At a finite endpoint the second term matters. Its absolute magnitude is at most $\|g/\omega\|\sqrt{rV/2}$, where $V=\sum_i\omega_i^2 q_i^2/(2r)$ is the potential energy remaining on the source and $g/\omega$ denotes the vector with components $g_i/\omega_i$. This follows by Cauchy–Schwarz.

When the displacements relax to zero, the signed area relative to the baseline launch $(1,0)$ is $d_1+kd_2$, where $k=(g_2/\omega_2)/(g_1/\omega_1)=0.43826015$. Its largest absolute value at fixed initial energy is $\sqrt{1+k^2}=1.09182048$ times the baseline. At $d=(k,-1)/\sqrt{1+k^2}$ the eventual area vanishes. Positive and negative portions of the emitted field then cancel in the integral.

Reflection of $(1,0)$ across the area vector $(1,k)$ gives $((1-k^2)/(1+k^2),2k/(1+k^2))$. These are the only two rest displacements with the same **signed** area as the baseline on the unit energy circle. The line $d_1+kd_2=1$ intersects that circle twice. This makes them a direct test of whether knowing stored energy and eventual coherent area suffices to determine the shell response.

## Width and early energy on a stationary source

For the following predictions keep $r$ fixed and set the returning wave to zero. Use time $s=\omega_1\sigma$. The unit-energy coordinates are $z=(\omega_i q_i/\sqrt{2rU_0},\sqrt{r/(2U_0)}p_i)$ in position-then-momentum order. Define $D=\mathrm{diag}(1,4)$, $h=(g_1,g_2)/\sqrt{\omega_1}$, and $c=(0,0,-h_1/2,-h_2/2)^{\mathsf T}$. The dimensionless source and emitted field satisfy

$$
z'=Az,\qquad A=\begin{pmatrix}0&D\\-D&-hh^{\mathsf T}/2\end{pmatrix},\qquad i=c^{\mathsf T}z .
$$

The identity $d\|z\|^2/ds=-4i^2$ and decay of all modes give the same total $\int i^2 ds=1/4$ for every unit rest displacement. The parent normalization gives proper one-sided fluence $\int I^2 d\sigma=0.0615$ for all five states below. For $P_n=\int_0^\infty s^n e^{A^{\mathsf T}s}cc^{\mathsf T}e^{As}ds$, the zeroth matrix is $P_0=\mathbb{1}/4$. The higher intensity moments follow from $A^{\mathsf T}P_n+P_n A=-nP_{n-1}$. The width is the standard deviation of the emitted intensity in proper time.

| Source at rest | Signed area / baseline | Mean emission time | RMS width | Energy released by one fast-mode period |
|---|---:|---:|---:|---:|
| Baseline | 1.000000 | 0.00100750 | 0.00037663 | 55.44% |
| Reflected, positive second displacement | 1.000000 | 0.00084273 | 0.00068532 | 54.46% |
| Reflected, negative second displacement | 0.355502 | 0.00074448 | 0.00035547 | 83.51% |
| Maximum area, positive second displacement | 1.091820 | 0.00098000 | 0.00055957 | 48.77% |
| Sign partner of maximum | 0.739982 | 0.00090751 | 0.00028568 | 70.19% |

Equal energy and equal signed area still allow an **81.96% increase in RMS width** for the second positive-area-matched state. The intensity in a fixed time window gives a second, independent comparison. Let $B$ insert the two rest displacements into the four-dimensional state, and set $T=e^{A\pi/2} B$, advancing one fast-mode period ($0.00103909$ in proper time). The fraction of initial energy released by then is $d^{\mathsf T}(\mathbb{1}-T^{\mathsf T}T)d$. The smallest and largest eigenvalues bound that fraction across **all** unit rest displacements. They are 0.487546 and 0.871804, and both are attained. At its maximum signed area the source has released 0.487661 of its energy by then, only 0.000115 above the minimum. The five launches alone would miss the full attainable range.

The calculation solves the moment equations and compares the signed area, all products of the two basis waveforms through second order in time, and the finite-window energy with direct time integration. The moving source can gain or lose energy through returning radiation and through work done as its radius changes. These static intensity and timing predictions therefore characterize the input preparation. The subsequent scalar turn, shell expansion and charged matter production require the coupled evolution. [Prediction code](predict.py) · [Full-precision results](results.json)

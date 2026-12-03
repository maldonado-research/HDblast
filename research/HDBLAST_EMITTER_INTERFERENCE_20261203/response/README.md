# How early can the source predict the first scalar ascent?

A neutral precursor first becomes possible near shell field $\phi=0.03$. Before reaching it, the field has to climb a potential of height $0.111$ from $\phi=0.004$ to $0.012$. The electromagnetic wave initially accelerates the field over an even shorter interval. By $\phi_g=0.0005$ the gauge coupling $K$ has already reached its plateau. We chose this early field value to ask how much of the later outcome is determined during the first push. Times and field strengths below are in model units. [Parent field and energy equations](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp)

## A calculation from the source's initial state

Freeze the emitting surface at its initial radius $r$, neglect the wave returning to it, and release its two oscillations from the specified displacements at rest. Write $u_j=\omega_jQ_j/r$, $p_j=P_j$, $\Omega=\mathrm{diag}(\omega_1,\omega_2)$ and $g=(g_1,g_2)^T$. The linear equations and collar-directed wave are

$$
\dot u=\Omega p,\qquad \dot p=-\Omega u-\tfrac12g g^T p,\qquad I=-g^Tp/(2r).
$$

We propagate this system by its matrix exponential. Feed the resulting wave, with its original amplitude, directly into a second system at the fixed initial shell radius $a=2$. The one-way path assumes perfect transmission. A constant travel delay would shift only the time origin for a stationary shell initially at rest. Put $X=D_s/K$ and $B=2C/a$. Here $D_s$ denotes the electromagnetic displacement variable. Up to the early evaluation point the stationary receiving shell obeys

$$
\dot C=X,\qquad \dot D_s=4I-2X-4KC/a^2,\qquad
\dot\phi=p_\phi,\qquad \dot p_\phi=\tfrac12 K'(\phi)(X^2-B^2).
$$

The source and receiver calculation uses the inherited smooth $K(\phi)$, the source frequencies, couplings and initial state. It needs no subsequent full-shell trajectory. Once the scalar passes $\phi_g$, its energy stays constant up to the barrier in this stationary approximation. Thus $p_\phi^2/2>0.111$ suffices for crossing in the approximation and $p_\phi^2/2<0.111$ gives a turn. We separately drive the same receiver model with the incident waveform recorded at the live shell. The latter comparison includes the effects of wave propagation and feedback already present in that waveform. Both calculations repeat fourth-order Runge–Kutta steps at two temporal resolutions.

## Work delivered to the moving shell

On the live histories the initial potential and neutral force vanish below $\phi_g$. The recorded electromagnetic fields, coupling and radius therefore provide an independent work check at the evaluation point,

$$
\tfrac12 p_g^2=\tfrac12\int X^2\,dK-\tfrac12\int B^2\,dK-3\int p_\phi^2\,d\log a .
$$

On the plateau, let $E=p_\phi^2/2+V(\phi)$ and $v_E=\sqrt{2E}$. During the first uphill motion,

$$
\frac{dv_E}{d\phi}=-3H\frac{p_\phi}{v_E},\qquad 0\le p_\phi/v_E\le1 .
$$

For a trial bound $-0.25\le H\le0$ from $\phi_g$ through the first turn or barrier exit, this implies $p_g\le v_E\le p_g+0.008625$. If the lower limit exceeds $\sqrt{2(0.111)}$, a turn below the top is impossible. If the upper limit is smaller, the top is inaccessible during this ascent. The calculation reports both the prospective classification and the actual range of sampled expansion rates. Several failed launches contract faster than 0.25 during their ascent and violate the trial assumption.

The same differential inequality gives the minimum peak contraction needed to cross from any measured subthreshold $p_g$,

$$
 \max(-H,0)_{\mathrm{peak}}\ \ge\ \frac{\sqrt{2(0.111)}-p_g}{3(0.012-0.0005)} .
$$

For example, the positive reflected case on the twofold grid would require a peak contraction rate of at least 3.356. Its largest sampled rate before turning was 0.447. The negative reflected case required 4.798 and reached 0.590. The peak in the inequality concerns the interval from the evaluation point to the top of a putative first ascent. A history that turns earlier only measures the peak up to its turn. The bound is necessary and its converse need not hold. The same calculation evaluates the signed electric, magnetic and geometric work directly from the trace and repeats the quadrature on every second sample.

## Results

| Source at the same stored energy | Stationary source and receiver, $E_g$ | Stationary receiver with recorded incident wave, $E_g$ | Full simulation, $E_g$ | First live ascent |
|---|---:|---:|---:|---|
| Original | 0.11364 | 0.11276 | 0.11285 | Crossed |
| Reflected, positive | 0.06345 | 0.06308 | 0.06315 | Turned |
| Reflected, negative | 0.04704 | 0.04661 | 0.04671 | Turned |
| Maximum signed area, positive | 0.09738 | 0.09674 | 0.09681 | Turned |
| Maximizing displacement with second mode reversed | 0.09300 | 0.09219 | 0.09229 | Turned |

The table uses the twofold radial grid. The initial-state approximation classifies all five sampled first ascents correctly. The 13 standard source and grid combinations are repeated numerical tests of those five preparations. Across them its gate energy differs from the full calculation by at most 0.77%. Giving the stationary receiver the measured incident waveform reduces the maximum difference to 0.21%. The trial contraction ceiling holds on five of the 13 rising intervals. The positive reflected preparation has the same relaxed signed emission area and available source energy as the original, yet its wave delivers only about 56% as much early scalar kinetic energy. This calculation identifies a response to the time profile of the incoming field. A complete time series retains information lost on replacing a wave by its fluence and area. Neutral production, charged production, gravity after the first ascent and astronomical observables require additional evolution. [Live emission tests](../runs/) · [Wave moments](../prediction/)

## Nearby angular threshold prediction

Keeping the energy fixed, write the two normalized initial displacements as $(\cos\theta,\sin\theta)$. Before reading the new coupled angular scan, we solved for two nearby model angles where the source-only stationary calculation just supplies $E_g=0.111$. The five main preparation outcomes were known by then. On the interval $[-\arctan k,\arctan k]$ defined by the source parameters, the stationary test gives roots near **−0.13881 and +0.16458 radians**. We bracket each change in sign on a discrete angular grid and refine the root. A discrete scan alone cannot exclude additional narrow crossings. Shell contraction can shift these limits because it contributes energy during the full climb. [Source-only forecast and live energy budgets](results.json) · [Coupled angular search](../angles/)

A second estimate uses one historical full-shell calculation. At $\theta=0$ the earlier full simulation had a surplus of $0.00356637$ at the barrier top. Its stationary estimate gives $0.00264139$. We added the difference, $0.00092498$, to the predicted stationary surplus at every other angle. This assumes the correction for propagation and moving-shell work varies little near the original preparation. The formula and the two estimates were logged without inspecting the coupled angular results while that scan was already running. Shape-preserving cubic interpolation of the 33 stationary points gives **−0.16293 and +0.19014 radians**. Running the stationary source and wall again at the estimated boundaries gives −0.162917 and +0.190125. The interpolation error is below 0.000014 radians on either side. [Earlier full-shell control](../../HDBLAST_POLARIZATION_EMITTER_20261203/barrier/results.json)

The fourfold live run crossed at −0.16296 and turned at −0.16457 radians on the negative side. It crossed at +0.19200 and turned at +0.19362 on the positive side. Both the twofold and eightfold reruns gave the same endpoint classifications. The zero-calibration prediction underestimated both widths by roughly 15%. Both one-control estimates are still on the passing side, about 0.000030 and 0.00187 radians from the nearest measured bracket endpoints. The later test at ±0.178288 radians selects equal individual mode energies using the fourfold bracket information. The stationary forecast predicts two turns there, while the calibrated forecast allows the positive orientation to cross and predicts a turn for the negative orientation. Both the fourfold and eightfold coupled runs gave that split. This tests transfer of a single energy correction across nearby orientations. The threshold concerns only the first potential ascent. [Measured angular brackets](../angles/)

## Reproduction

From the study root, the following command reads the live suite and its regenerated NPZ histories.

~~~sh
python -I -B response/check.py --runs /path/to/runs/results.json \
  --traces /path/to/traces --output /tmp/interference-response.json
~~~

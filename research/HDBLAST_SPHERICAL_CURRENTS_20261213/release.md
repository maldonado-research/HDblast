# What happens when the missing fields can respond?

**The sign of the long wave's cumulative work changes when we let more fields respond.** This is a numerical experiment on a prescribed background. It follows the [two-wave test](results.md) and the [decomposition of the current](closure.md). It was designed after inspecting the first trajectories.

## Matched histories

Start at $s=360000$ using the four primary histories in [paths.npz](paths.npz). Keep the two magnetic and two electric coefficients at that time. Set the additional coefficients, particles and work counters to zero. Cubic splines prescribe the radius ratio and scalar speed from the corresponding primary history, sampled every 240 in $s$. Recompute the local current and evolve **every** retained field with that current. The current and field both differ between experiments. The [prescribed-current calculation](restart.md) addresses a separate question.

Use the same cold source, stored momenta and implicit kinetic midpoint as in the [coupled model](model.md). Classical half steps use the exact matrix exponential at the midpoint drive, with squared growth rate $c_n(g-c_n)$ and trigonometric evolution when this is negative. Compute scalar work by the change of wave energy in those half steps. Particle mass uses the midpoint radius and its accumulated correction is recorded separately. A gradient has no magnetic amplitude, so $K_G=-y_G^2/2$. Across 44 runs the largest recorded absolute error in local versus projected work, per-mode balance or particle balance was below $1.8\times10^{-16}$. These balances alone cannot establish a reliable work sign.

## Signed work at $s=525600$

Values are $K_3$ in units of $10^{-14}$, integrated **from the restart**. A negative number means that the current gave energy to the long wave. Positive means it took energy from that wave.

| Components | Coincident 0 | Coincident 1 | Disjoint 0 | Disjoint 1 |
|---|---:|---:|---:|---:|
| 2 · +3 and +12 | −1507 | −1234 | +1017 | +1595 |
| 3 · add +14 | +0.683 | +0.805 | +6.87 | +7.51 |
| 4 · add first gradient | +2.42 | +3.10 | +1.53 | +1.83 |
| 7 · add +16, −14 and second gradient | +10.67 | +7.83 | −16.66 | −8.74 |

The four-component result is positive for both pulses and both geometries at **both** checkpoints. At the earlier $s=470400$, the seven-component values in the same order and units are $+3.46,-2.74,-0.613,-4.59$. At the later checkpoint the two- and seven-component signs disagree in every column. The seven-component result does not settle the sign in a complete field calculation.

There is a much larger effect on the particle budget. With coincident maxima and pulse 0, scaled particle energy $D$ at the later checkpoint changes from .001985 to .01319, .008806 and .01224 respectively. In the seven-component case $K_{+16}\simeq.00539$, more than twice $K_{+12}\simeq.00249$. The highest retained positive harmonic is already important. There is no evidence here that the neglected harmonics are small.

## How the basis is built

Use $t_h=|z_1|^2$, $r_h=\sqrt{t_h(1-t_h)}$, $\phi_j=\arg z_j$, $p=\sqrt{11}t_h^5$. In order, the local axes are the real and imaginary parts of $e^{10i\phi_1}\theta$ and the Hopf one-form. The short wave is $(p,0,0)$. Let $\psi=11\phi_1+\phi_2$. The long orientation $\chi$ is $9\phi_1$ or $10\phi_1-\phi_2$. The integer maps from the two original phases have nonzero determinants 9 and 21, so $\chi,\psi$ are independent uniform phases. For the first additional pair of fields put $a=\sqrt{13/11}$, $v=ap(12t_h-11)$ and $w=24apr_h\sin\psi$. Then
$$
 Z_{14}=(12v,0,w)/\sqrt{168},\qquad G_1=(2v,0,-w)/\sqrt{28}.
$$

For the next three fields put $L=\sqrt{15/11}(66-156t_h+91t_h^2)$ with derivatives in $t_h$, $U=(pL,0,0)$ and $C=\operatorname{curl}U=(12pL,0,2pr_hL'\sin\psi)$. In the [harmonic decomposition](closure.md) this polynomial has index 2 and scalar degree 14. The longitudinal part $D_0=-\nabla\operatorname{div}U/224$ is
$$
 D_0=\frac p{224}\left(
 2(12t_h-11)L'-4r_h^2L''\cos^2\psi,\,
 -4r_h^2L''\cos\psi\sin\psi,\,
 -24r_h L'\sin\psi\right).
$$
With $T=U-D_0$ the remaining unit profiles are
$$
 Z_{16}=\frac{C+14T}{30\sqrt{182/240}},\quad
 Z_{-14}=\frac{16T-C}{30\sqrt{2/210}},\quad
 G_2=\frac{D_0}{\sqrt{52/224}}.
$$

The [independent basis test](curlcheck.py) uses polynomial fields in a Killing frame, finite differences along great circles and an explicit basis rotation. The numerical grid checks orthonormality as well. These seven profiles are a selected subset of the allowed band, with two curl-free fields. There is no evolution of spatial charge density enforcing Gauss's law.

## Spatial and temporal sensitivity

Use Gauss–Legendre integration in $t_h$ and midpoint integration in the phases. One may fold both angles onto $[0,\pi]$. Simultaneously negating the two angles reflects the second and third vector components. Mapping $\psi$ to $\pi-\psi$ and negating $\chi$ reflects the second component. These transformations preserve the inner products and conditional momentum history. For up to four fields only $\sin\psi$ enters, so the range of $\psi$ halves once more.

The displayed rows use [two, three, denseB and sevenC](release.json), with spatial counts $(16,6,1)$, $(16,6,4)$, $(48,6,8)$ and $(36,8,12)$ respectively and time step 96. The two-component restart agrees with work from contact to within .0085% relative at the eight comparisons. In the four-component case the coarsest mesh understates coincident pulse 1 work by about a factor of ten at the later time. The sign stays positive on all six meshes. For seven components the later signs agree on all four meshes. Relative to $(24,6,8)$ at step 96, halving the step changes the later work by up to .72%, whereas moving to $(36,8,12)$ changes it by up to 11.86%. These are observed changes, without a convergence proof. The three-component comparison uses just one mesh.

See [the driver](release.py), [field solver](release.cpp) and [comparison checks](compare.py). A decisive extension would evolve the shell from contact with a widening set of fields, particle transport, and a current satisfying charge continuity. It would need to bound the remaining field response and the work error relative to $|K_3|$ before assigning a physical sign.

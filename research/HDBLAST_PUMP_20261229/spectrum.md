# Independent spectrum check for the quantized pump

[Variational data](spectrum.csv) · [Code](spectrum.py) · [Conservative bounds](budget.csv)

For source B at $g=10$, the least energy compatible with the exact pure field state at $R=3.05$ exceeds the available conformal budget even after allowing for the energy of the interacting vacuum. This check uses floating-point quadrature. The [separate bounds](budget.py) give the conservative comparison for both sources.

| Grid | Fixed-field minimum | Correlated trial | Difference | Budget $H$ | Margin |
|---|---:|---:|---:|---:|---:|
| 128 levels | 10.026364 | 6.175568 | 3.850796 | 2.922066 | 0.928730 |
| 256 levels | 10.706680 | 6.459279 | 4.247401 | 2.921766 | 1.325634 |
| 512 levels | 11.365487 | 6.734965 | 4.630522 | 2.921692 | 1.708830 |
| 256 levels, finer radial grid | 10.706687 | 6.459279 | 4.247408 | 2.921772 | 1.325636 |

## Minimum at fixed field state

A pure field marginal forces a product with the pump. Positivity confines the joint density operator to the support of that marginal tensored with the pump space, even if the pump is mixed. For each [saved mode](modes.csv), let $d=1-|z|^2$, $Q=|1+z|^2/(2nd)$, $C=-\operatorname{Im}z/d$. Purity gives the momentum variance $(1/4+C^2)/Q$. With $t=Y^2$ and $\omega_n=\sqrt{n^2+g^2t}$, taking the field expectation yields the one-dimensional operator

$$
 K=-\tfrac12\partial_Y^2+U(Y^2),\qquad
 U(t)=\frac{t-1}{2}+\sum_n n^2\frac{(2\omega_n Q-1)^2+4C^2}{8Q}.
$$

This permits arbitrary pump means. The potential is convex in $t$ since only $-\omega_n/2$ contributes curvature per oscillator. At $t_0=0.075$ put $b=U'(t_0)>0$. The tangent gives a harmonic lower comparison. By the min–max principle the first excited energy is at least $F=U(t_0)-bt_0+3\sqrt{2b}/2$.

Use the lowest Rayleigh–Ritz vector in an even Hermite basis. For its normalized expectation $\mu<F$ and variance $v=\|(K-\mu)\psi\|^2$, Temple's inequality gives $\mu-v/(F-\mu)\le\inf K\le\mu$. This follows by averaging $(K-\inf K)(K-F)\ge0$ on the spectrum. Evaluate the residual on the full wavefunction, including components outside the finite basis.

## Full ground energy

A correlated trial state uses a centered Gaussian pump probability of variance $T=0.0327$ and conditional real oscillator ground functions of widths $r_n=\sqrt{n^2+g^2(s+LY^2)}$, with $s=0.0193$, $L=0.464$. The derivative of each normalized real function is orthogonal to it, with squared norm $(r_n'/r_n)^2/8$. Including the pump kinetic cost gives the upper bound

$$
 E_{\rm ground}\le E_{\rm trial}
 =\frac1{8T}+\frac{T-1}{2}
 +\mathbb E_Y\sum_n n^2\left[\frac{(\omega_n-r_n)^2}{4r_n}+
 \frac1{16}\left(\frac{g^2LY}{r_n^2}\right)^2\right].
$$

Subtracting the trial energy from the Temple estimate gives the difference column. The margin subtracts the [simulated budget](start.csv) once more. These tests assume the same energy available above the interacting ground and require the exact pure marginal. They leave approximate states and the work supplied in a fully quantized launch open.

Run **python3 -IB spectrum.py** to verify or append **--write** to regenerate. The calculations use 16, 32 and 48 even basis functions at oscillator frequencies 16, 20 and 24 with Gauss–Hermite orders 384, 768 and 1536. Independent order 3072 gives the residual. The final two Rayleigh estimates differ by less than $2\times10^{-11}$, with final Temple corrections below $7\times10^{-11}$. Adaptive integration of the trial energy on the half-line agrees with order 768 Gauss–Hermite quadrature within $10^{-10}$. These are numerical checks at fixed cutoffs. The dependence on the number of retained levels is appreciable.

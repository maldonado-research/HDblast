# Can the electric field reverse after the external drive is switched off?

**HDblast Cloud 6 · 12 December 2026 · Follow-up to Cloud 6, first published in Cloud 7**

[One-page chart](release.pdf) · [Original model](feedback.md) · [Initial design](plan.md) · [Extended endpoint decision](extension.md)

**Yes in this finite model.** In the central test the field was still positive at release. With no further work by the source, the current drove the electric field through zero at about 3.38 pulse widths. At six widths about 27% of the combined energy was back in the electric field. Only the electric field reversed. The calculation has no shell, expansion or gravity.

## Why test this?

In the [public quantum pulse study](https://doi.org/10.5281/zenodo.25135595) the imposed external driving term was negative on the falling side of the pulse. The coupled field at $T=8$ reversed at $s/T\simeq1.6445$. Continuing that drive could help cause a sign change. Here we end the drive while the field is positive and ask whether the charged modes can cause a later reversal by themselves.

## What changes

Use the finite-mode, collisionless system, normalization and instantaneous-vacuum subtraction in [feedback.md](feedback.md). The reference field without current is $e_b(x)=\mathrm{sech}^2(x)$, $x=s/T$. The actual field obeys $e'=e_b'-j$, with primes denoting differentiation in $s$. In the sharp tests, freeze the **reference** field at its value when $x=c$. This leaves the actual field, vector potential and charged states continuous. Once the drive stops, $e_b'=0$ and
$$
e'=-j,\qquad r'=ej,\qquad (e^2/2+r)'=0.
$$
If the current were removed as well, the electric field would stay constant. With the current present a zero is reached once the net current impulse equals the electric field at release. Once $e$ is negative and the current is still positive, the modes supply energy back to the field.

The tapered test instead uses $e_b(x)=\mathrm{sech}^2(z(x))$, with $h=0.25$, $c=1.25$, $x_0=c-h/2$. Take $z=x$ up to $x_0$, $z=x-(x-x_0)^2/(2h)$ for the next $h$, and $z=c$ thereafter. Both the reference field and its first derivative join continuously. This ends the drive at 1.375. The reference field in this construction is an antiderivative of the external drive. Holding that reference constant does not constrain the actual field.

The [release integrator](release.py) keeps the original split rotations. For the drift use the exact tanh primitive before the taper, eight-point Gauss–Legendre integration on each signed drift in the taper, and a linear primitive after release. Steps are aligned with the joins. The work calculation uses changes in the reference field alone with $p=e-e_b$ held constant during drift. It stays exactly fixed in all saved runs after release.

## Results

Time is measured from the previous pulse center in units of the reference width. Electric fields are divided by $E_0$. The final column gives the fraction of conserved total energy in the electric field at time 6. The total differs between releases. This is not a thermal conversion efficiency.

| How the drive stops | Field at release | First zero, main band | First zero, wider band | Field at 4, main | Field energy at 6, main |
|---|---:|---:|---:|---:|---:|
| Sharp at 1.125 | +0.24771 | 4.13736 | 4.14290 | +0.01135 | 12.3% |
| Sharp at 1.250 | +0.17319 | 3.37876 | 3.38339 | −0.05068 | 27.3% |
| Taper from 1.125 to 1.375 | +0.16315 | 3.37839 | 3.38302 | −0.05072 | 27.3% |
| Sharp at 1.375 | +0.10875 | 2.71667 | 2.72045 | −0.10408 | 42.8% |

The [ten initial runs](release.json) ended at four widths. The earliest cutoff had no sign change by then. We chose the [eight longer tests](extend.json) **after seeing that positive endpoint**. They repeated the common trajectories through that time and ran to six widths. The listed zeros use linear interpolation across the first sign change. Increasing the band shifts the times more than refining the step. The displayed digits describe these calculations.

The central sharp test has combined density $0.0822210 E_0^2$ at release. By the first zero nearly all of this is in charged modes. By six widths the field is about $-0.21182 E_0$, corresponding to density $0.022435 E_0^2$. Matter has $0.059786 E_0^2$. This return can occur without work from an external source after release.

## Checks and limits

- The main momentum quadrature has $576\times28$ nodes on $|k|\le11$, $0\le u\le2$, with 256 steps per width. The wider band uses $832\times40$ nodes on $|k|\le13$, $0\le u\le3$. For both central releases we also ran 128 steps per width and, separately, $720\times36$ nodes on the main band. The first zero changed by less than 0.000010 with step size and less than $4\times10^{-9}$ with this quadrature refinement.
- The maximum absolute energy error following release was below $3.54\times10^{-9} E_0^2$ over all runs. The largest full-history discrepancy was below $1.21\times10^{-7} E_0^2$. The largest squared spin-length error was below $1.2\times10^{-12}$. The main histories agree with the public reference samples before each change.
- [An independent time integrator](spinor.py) uses complex Dirac spinors, DOP853, explicit driving derivatives and restarts at the joins. On a reduced $24\times6$ momentum quadrature, the largest absolute difference in potential, field, work or matter energy at integer report times through four widths was below $7.36\times10^{-7}$ at 256 steps per width and $4.52\times10^{-8}$ at 512. It uses the same band definition and subtraction.
- No time-step test removes the finite cutoff. The source is imposed before release. The model does not demonstrate a continuum current, particle collisions, entropy increase, a hot plasma or the origin of the universe.

## Reproduction

Use Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. Matplotlib 3.10.8 is optional to redraw the PDF. Start in this directory. The original model files are included for reference.

~~~sh
export OPENBLAS_NUM_THREADS=1
sha256sum -c design.sha256
python -I -B release.py
python -I -B extend.py
python -I -B spinor.py
python -I -B chart.py
~~~

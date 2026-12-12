# Does the reversal survive a change in the high-momentum response?

**Yes for the tested pulse and bands.** A current reverses the field after the external drive ends. Increasing the momentum radius from 12 to 32 moves the first zero by 0.01207 pulse widths with the original subtraction. Matching the low-frequency charge reduces this shift to 0.000741, about 16 times smaller. This measures sensitivity to two finite cutoffs. It gives no error estimate for an infinite-band solution.

## Preparation and definitions

The [earlier release tests](release/README.md) began in an instantaneous vacuum at a small nonzero field and used cylindrical bands. The [high-momentum proof](tail.md) identifies a problem with such a reset in a spherical cutoff example. Here we start at exactly zero field. Use the spin equations, units and trial species of [the linear analysis](linear.md), with $T=8$, $x=s/T$ and spherical reference radius $\Lambda$. The reference potential is zero. Use the instantaneous negative eigenstate of each mode at $x=-7$. Set $a(-7T)=-\int_{-7T}^0 e_b(s/T)\,ds$ so the **current-free** potential would be zero at the pulse center.

Drive by $F=d e_b/ds$, where
$$
e_b(x)=I_{\mathrm{clip}((x+7)/2,0,1)}(6,6)\operatorname{sech}^2 z(x).
$$
Here $I_u(a,b)$ is the regularized incomplete beta function. In the main tests $z=x$ up to $x=1.125$, then $z=x-2(x-1.125)^2$ until 1.375, then $z=1.25$. This ends the drive continuously. For the smoother control take $dz/dx=1-I_{4(x-1.125)}(5,5)$ through the join. For the continued drive take $z=x$ throughout. The main taper is only once continuously differentiable. The smooth-pulse estimates in [tail.md](tail.md) do not directly apply to these nonlinear histories.

Let $j,r$ denote current and energy above the instantaneous negative levels. In the original runs labelled “bare” use $\kappa=0$. In the matched runs use the [weak-field coefficient](linear.md) at each cutoff. The drive is held fixed across these two calculations. We solve
$$
a'=e,\qquad Z e'=F-j,\quad Z=1-\kappa,\qquad
r_m=r-\kappa e^2/2,\qquad
e^2/2+r_m=Z e^2/2+r=\int_{-7T}^s e F\,ds .
$$
Here $a$ denotes the potential. With $F=0$, the matched current $j_m=j-\kappa e'$ is $j/Z$. The matter contribution $r_m$ need not be positive during an arbitrary field.

## Results

The last four columns are evaluated at six pulse widths. $W$ is total external work since the start. The field share uses the split $e^2/2+r_m$.

| Subtraction | Radius | First zero in $x$ | $e$ | $r_m$ | $W$ | $e^2/(2W)$ |
|---|---:|---:|---:|---:|---:|---:|
| Original | 12 | 3.396536 | −0.208996 | 0.060066 | 0.081906 | 26.66% |
| Original | 16 | 3.400250 | −0.208376 | 0.060099 | 0.081809 | 26.54% |
| Original | 24 | 3.405190 | −0.207570 | 0.060145 | 0.081688 | 26.37% |
| Original | 32 | 3.408602 | −0.207019 | 0.060177 | 0.081606 | 26.26% |
| Matched | 12 | 3.355118 | −0.215749 | 0.059629 | 0.082903 | 28.07% |
| Matched | 16 | 3.355518 | −0.215661 | 0.059631 | 0.082885 | 28.06% |
| Matched | 24 | 3.355774 | −0.215606 | 0.059632 | 0.082875 | 28.05% |
| Matched | 32 | 3.355859 | −0.215587 | 0.059632 | 0.082871 | 28.04% |

Between radii 12 and 32, matching reduces the absolute shifts of the final field, assigned matter energy and external work by factors of about 12, 41 and 9 respectively. In the radius-32 matched test the field is still +0.16286 at release. After passing through zero, it recovers about 28% of the total energy by six widths without further work by the source.

**One unresolved comparison.** The raw final current $j$ shifts by $1.72\times10^{-5}$ after matching, larger than the original $6.30\times10^{-6}$. The corresponding shift in $j_m$ is about $2.49\times10^{-6}$. Raising the main quadrature order from 48 to 64 at radius 32 changes $j$ by $2.31\times10^{-5}$ at the final sample. An order-80 run is much closer to order 64. We cannot reliably rank the cutoff sensitivity of the final instantaneous current from the main runs.

## Controls and numerical method

* Removing both current and matching leaves $e=\operatorname{sech}^2(1.25)=0.280415$ after release with no reversal. At matched radius 16 the continued drive reverses at 1.64172. Smoothing the release gives 3.35580, compared with 3.35552 for the main taper.
* At matched radius 12 a constant potential shift of 5.25 with opposite canonical-label translation changes the field at stored samples by less than $4\times10^{-14}$. Replacing rational rotations by sine and cosine changes it by less than $1.4\times10^{-11}$.
* The four main radii use 256, 320, 384 and 512 steps per width. [The quadrature](current.py) uses composite Gauss–Legendre rules in longitudinal slices with a separate transverse split near the axis. Nominal order 48 denotes the inner longitudinal rule per segment. At radius 32 the main grid has 34,944 nodes. Increasing to 768 steps changes the zero by less than $8.4\times10^{-7}$ and the sampled field by less than $1.2\times10^{-7}$. Increasing order to 80 at 512 steps changes the zero by less than $1.4\times10^{-7}$ and the sampled field by less than $1.2\times10^{-6}$. The order-32 grid gives a larger sampled field change of about $5.85\times10^{-5}$.
* In development a fourth-order trial at radius 32 and 256 steps had a work discrepancy about $8.35\times10^{-5}$. We changed the method and increased resolution. The sixth-order coarse control still has a discrepancy of $3.54\times10^{-6}$. Across the other 18 runs, maximum absolute work discrepancies are below $6.0\times10^{-8}$ and squared spin-length errors below $1.4\times10^{-11}$. These compare the two sides of the energy identity at full steps.

[The solver](current.cpp) composes symmetric drift, rotation and drift substeps using the seven signed sixth-order weights in [current.py](current.py). During drift $p=Ze-e_b$ and the spins are fixed. Integrate $(p+e_b)/Z$ with eight-point Gauss–Legendre quadrature and use $\Delta W=[p+(e_{b,i}+e_{b,f})/2]\Delta e_b/Z$. During rotation hold $a$ fixed, rotate each spin and subtract the time integral of $j$ from $p$. The constant longitudinal projection gives a linear term. The transverse impulse follows by integrating $y'=-2\omega x$ in the moving basis of [linear.md](linear.md). The default rotation uses the phase of the diagonal Padé approximant of order [4/4]. Its phase error starts at ninth order. The trigonometric control uses the same splitting. Zeros are linearly interpolated between full steps.

[The 19 histories](current.json) store $x,e,r_m,W,a,j$ at intervals of one eighth of a width from the pulse center. The key “work_change” measures the maximum absolute change after 1.375, including the continued-drive control. The [design](design.md) records prior choices. Numerical refinements and the two-time test were developed during the study.

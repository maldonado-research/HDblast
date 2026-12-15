# One subtraction scale for all birth times

[Study guide](README.md) · [Fixed-cutoff identity](work.md) · [Single parent](ledger.md) · [Switching limits](ramps.md) · [Earlier pair spectrum](../HDBLAST_SOFT_20261215/window.md) · [Code](ensemble.py) · [Results](ensemble.csv)

A parent born just before readout experiences only a fraction of the rise and fall of the interaction. **At fixed ramp duration, the mean excess energy can tend to zero while the ratio of pair energy to participating parent energy diverges.** This happens with either of two clocks in the prescribed experiment below. The distinction matters if a large energy ratio is taken to suggest substantial heating.

There is a second issue with comparing work terms across many births. The dimensionless Fourier cutoff for each pulse includes its duration. Averaging the finite parts before converting them to a common scale can change the apparent size of each term. Here the conversion accounts for 32.7% to 68.7% of the expansion term at a particular reference scale. It cancels in the final excess.

## Experiment

Use the earlier spin-averaged, spontaneous, leading adiabatic pair kernel. Set $v=\ln a$, birth $z\in[0,T]$, $q=q_i e^{-3v/2}$, $q_i=20$, $G=gq_i$, $g=5.1\times10^{-7}$ and $\mu=0.01$. Times are in inverse mass units, comoving energies and frequencies in units of $m$. Define

$$
 u=e^{z/2},\quad y=e^{v/2},\quad U=e^{T/2},\quad
 P=\tfrac12\sqrt{1-4\mu^2}\,u^2,\qquad
 \Omega=\sqrt{P^2+\mu^2y^4}.
$$

Use conformal time $t=2(y-u)/G$ from birth to $L=2(U-u)/G$ and $r=t/L$. The second clock is proper time for a **comoving observer**, $p=2(y^3-u^3)/(3G)$, ending at $A=2(U^3-u^3)/(3G)$. The moving parent has a different proper time. Births add incoherently. The normalized measure for averages, written with positive integration elements, is

$$
 d\Pi=\frac{3e^{3z}|dz|}{e^{3T}-1}
     =\frac{3G u^5|dL|}{e^{3T}-1}
     =\frac{3G u^3|dA|}{e^{3T}-1}.
$$

For either clock $(s,D)=(t,L)$ or $(p,A)$ choose

$$
 h=R(s/\tau)R((D-s)/\tau),\qquad R(x)=b^2(3-2b),\qquad b=\min(1,\max(0,x)).
$$

Each experiment uses a **single** $\tau$ for every birth and horizon. The choices 25 and 6400 sample short and long ramps relative to the available ages. They are illustrative external times, with no microscopic calibration. If $D<2\tau$ the two factors overlap. The CSV records the fraction of all incident parents with such overlap. For $D\ll\tau$ even the peak amplitude is strongly suppressed. Compressing a fixed nonzero shape into each available age instead gives an excess proportional to $1/L$ at small $L$ and a divergent ensemble integral for this birth density, as shown in the earlier pair study.

All extensive quantities below are divided by the number of incoming parents and by $\eta$, the perturbative coupling factor. The reference is the **transition-weighted** mean $\langle\Omega_T N_L\rangle$, where $N_L$ is the count coefficient for one birth. The excess is $\Delta=\langle E_L-\Omega_T N_L\rangle$. The ratio is $\langle E_L\rangle/\langle\Omega_T N_L\rangle$. It is a ratio of two integrals. Neither the reference nor the ratio measures the whole cosmological energy budget.

## Common comoving scale

At fixed common comoving cutoff $\Lambda$ in the spectral variable $\sigma$, the upper limit in $x=L\sigma$ is $X=L\Lambda$. The [single-parent derivation](ledger.md) gives the expansion term and its logarithmic coefficient, with primes denoting $r$ derivatives,

$$
 B_{X,L}=C_L\log X+B_{*,L}+o(1),\qquad
 C_L=\frac{1}{2\pi}\int_0^1\Omega'(r)h^2\,dr.
$$

The [work identity](work.md) gives $W_{X,L}-B_{X,L}=\Delta_{X,L}$ before taking the limit. Subtracting $C_L\log(\Lambda/\lambda)$ in **both** terms and then letting $\Lambda$ grow yields

$$
 B_\lambda=\langle B_{*,L}\rangle+\langle C_L\log(\lambda L)\rangle,\qquad
 W_\lambda=B_\lambda+\Delta.
$$

For $C=\langle C_L\rangle>0$ and $L_{\rm eff}=\exp(\langle C_L\log L\rangle/C)$ in the stated units, the conversion is $C\log(\lambda L_{\rm eff})$. A simple average of the single-parent finite parts therefore amounts to adopting $\lambda=1/L_{\rm eff}$, a different scale as the ensemble changes. The CSV columns **B_age**, **C**, **C_log_L** and **L_eff** give the unconverted average, mean slope, conversion at $\lambda=1$ and effective age. **B1**, **W1**, **B2** and **W2** use the same two scales $\lambda=1,2$ across all cases. Doubling the scale adds $C\log 2$ to each term. These finite parts depend on the subtraction prescription. The difference is the smooth endpoint excess.

**Why the limit commutes with the birth average here.** Keep $T,\tau>0$ fixed. Near $L=0$, either clock gives $h=O(L^4)$ together with its first two $r$ derivatives. For $f_j=h\sqrt{1\pm P/\Omega}\,e^{i\phi}$, $\phi'=L(\Omega-P)$, the same bounds hold, while $\Omega'=O(L)$. For $x\ge1$, integrating twice by parts gives

$$
 F_j(r,x)=\int_0^r f_j(s)e^{-ixs}ds
 =i f_j(r)e^{-ixr}/x+O(L^4/x^2)
$$

uniformly in $r$. The first term vanishes at final readout. The spectral count density is $\sum_j(x+u_j)|F_j|^2/(4\pi)$ with $(u_+,u_-)=(0,2PL)$. Thus the final count is $O(L^8)$, the absolute first energy moment is $O(L^7)$ and $C_L=O(L^9)$. At intermediate times the squared leading term leaves the log. After integrating against $\Omega'$, the remainder $B_{X,L}-C_L\log_+ X$ is bounded by a constant times $L^9$, uniformly in $X$ near zero age. Here $\log_+ X=\max(0,\log X)$. For $\Lambda\ge1$,

$$
 |\log_+(\Lambda L)-\log\Lambda|\le|\log L|.
$$

The bound $O(L^9(1+|\log L|))$ is integrable at zero. Away from zero the same integrations by parts are uniform on compact age intervals since the joined profiles are $C^1$ with bounded piecewise second derivatives. Dominated convergence gives the shared-scale formula, including the youngest parents. The fixed-cutoff identity then gives the work result.

## When the entire history is short

There is an independent limit as $T\to0$ at fixed $G,\mu,\tau>0$. Let $L_m=2(U-1)/G$ be the maximum conformal age and $w(r)=r^2(1-r)^2$. The normalized density in $L/L_m$ tends uniformly to one. Both clocks give $h/(L/\tau)^4\to9w$ in $C^1$ uniformly over births. The two-component spin factor tends to its constant initial value with squared norm 2, and the phase tends to zero. Also $\Omega'_r/L\to 2G\mu^2$. For the transform $\widehat w(x)=\int_0^1w(r)e^{-ixr}dr$,

$$
 \int_0^1w^2dr=\frac1{630},\qquad
 \int_0^1(w')^2dr=\frac2{105},\qquad
 \int_0^\infty x|\widehat w|^2 dx
 =-\int_0^1\!\!\int_0^1 w'(r)w'(s)\log|r-s|\,ds\,dr=\frac1{72}.
$$

The logarithm follows by integrating the derivative transform against $dx/x$ with exponential damping and removing the constant using $\int w'=0$. To evaluate the polynomial integral, use $\int_0^r s^j\log(r-s)ds=r^{j+1}(\log r-H_{j+1})/(j+1)$, with harmonic number $H_n$. Parseval gives $\int_0^\infty x^2|\widehat w|^2dx=\pi\int_0^1(w')^2dr$. Convergence in $H^1_0$ controls both endpoint moments. The count per birth has leading factor $81(L/\tau)^8/(2\pi)$ times the first spectral integral, and the leading excess has factor $81(L/\tau)^8/(2L)$ times the derivative norm squared. Averaging the resulting powers of age gives, with $S=(L_m/\tau)^8$,

$$
 \langle N_L\rangle\sim\frac{S}{16\pi},\quad
 \Delta\sim\frac{27S}{280L_m},\quad
 C\sim\frac{9G\mu^2 L_m S}{700\pi},\quad
 L_{\rm eff}\sim L_m e^{-1/10}.
$$

The last relation follows from the slope weight proportional to $L^9$. Since $\Omega_T\to1/2$, the ratio minus one grows as $108\pi/(35L_m)$. **The excess per incident parent falls as $L_m^7$.** The denominator falls even faster. This limit concerns vanishing horizons with fixed ramps, a different experiment from [taking the ramp duration to zero](ramps.md) at fixed horizon.

## Numerical results

Proper-time ramps give the following endpoint coefficients. The CSV also includes the conformal control and the separate finite parts.

| $T$ | $\tau$ | Count | Excess | Pair / reference |
|---:|---:|---:|---:|---:|
| 0.31486 | 25 | 5.64374 | 0.0622269 | 1.01909 |
| 0.0258997 | 25 | 1.82482 | 0.0486439 | 1.05270 |
| 0.00253203 | 25 | 0.853797 | 0.0417837 | 1.09778 |
| 0.000252628 | 25 | 0.00450817 | 0.000916553 | 1.40661 |
| 0.31486 | 6400 | 2.52358 | 0.000230177 | 1.00016 |
| 0.0258997 | 6400 | $9.84\times10^{-6}$ | $1.77\times10^{-8}$ | 1.00360 |
| 0.00253203 | 6400 | $1.00\times10^{-13}$ | $1.94\times10^{-15}$ | 1.03882 |
| 0.000252628 | 6400 | $9.99\times10^{-22}$ | $1.95\times10^{-22}$ | 1.39117 |

At the shortest readout every pulse overlaps. The ratios for the two proper durations are close, yet the count coefficients differ by more than 18 orders of magnitude. These extremely suppressed results are sensitive to the assumed profile. Even a small process absent from the kernel could dominate. At the longest readout with $\tau=25$, changing from conformal to proper ramps changes the excess from 0.04842 to 0.06223. Fixing the clock is a physical choice of external forcing. Neither clock specifies a dynamical source, a renormalized stress tensor, scattering or a thermal observable.

## Verification

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B ensemble.py
~~~

Add **--write** to regenerate the 16 rows. Python with NumPy and SciPy suffices. The program checks the birth normalization, the oldest single-parent benchmark, the common scale shift and all CSV values with relative tolerance $10^{-8}$ and zero absolute tolerance. It evaluates small ages with log1p and expm1, rationalizes small energy gaps and computes the endpoint excess directly. Division of two tiny coefficients is performed only after the individual integrals are evaluated.

- The main calculation uses the time integrals in [the single-parent calculation](ledger.md). The integration triangle is sliced by smoothstep joins and graded near the edges. Earlier panels are combined by matrix multiplication. Within a panel the earlier coordinate runs from the panel edge to the later coordinate. Birth ages split at $\tau,2\tau,4\tau,\ldots$. The phase uses seven nonconstant terms of the integrated binomial series for the gap, with $\mu^2y^4/P^2<0.001$ throughout. Gauss orders per time and birth panel increase from $(18,12)$ to $(26,18)$ to $(36,24)$. The largest successive relative changes in the six raw integrals were $6.92\times10^{-8}$ and $4.04\times10^{-9}$ or less.
- For both clocks and durations the four small-horizon asymptotes are checked at $L_m=10^{-3},10^{-4},10^{-5}$. The largest relative discrepancy at the smallest test age was below $4.86\times10^{-7}$.
- An independent frequency calculation uses the shortest horizon with proper $\tau=25$, where even the oldest age is below $\tau$. Birth quadrature uses $z$ directly. The phase is integrated by eight-point Gauss quadrature. Expand $f_j(rs)$ in Legendre polynomials of $2s-1$ with coefficients $a_\ell(r)$, giving $F_j(r,x)=re^{-ixr/2}\sum_\ell a_\ell(r)(-i)^\ell j_\ell(xr/2)$ with spherical Bessel functions $j_\ell$. This computes both explicit work and expansion from their separate finite-cutoff integrals. Comparing degree 10 and 18 birth nodes against degree 14 and $9\Lambda+14$ birth nodes changed the four integrals by less than $2\times10^{-6}$ relatively. With common cutoffs 4, 8 and 16, the absolute residual $|W-B-\Delta|$ stayed below $6\times10^{-16}$. Relative discrepancies from the infinite-cutoff time calculation decreased monotonically. At 16 they were below $9.1\times10^{-9}$ in count, $9.54\times10^{-7}$ in excess and $2.94\times10^{-5}$ in $\langle B_{L\Lambda,L}\rangle-C\log\Lambda$ compared to **B1**. This last comparison includes the finite-cutoff tail.

These are refinement and consistency checks for the specified mathematical experiment. There is no observational input to the numerical comparisons.

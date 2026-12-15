# When the donor takes time to convert

[Study guide](README.md) · [Matrix checks](finite.py) · [Matched pairs](../HDBLAST_SHARED_20261215/shell.md)

A change in pulse duration can affect the sequence more than the efficiency of any single pulse suggests. **At the full exchange angle, a short rectangular pulse misses an empty shell with probability of order $\tau^4$, yet the mean deficit after a full Fourier sweep is of order $\tau^2$.** Shortening the spacing between successive starts slightly reduces that leading deficit. Compressing the entire schedule by a large factor can instead leave most donors unused.

## One source and a finite band

Set $\hbar=1$. Use $K=16$ matched pair labels and $K$ distinct initially filled donors. The donors have energy $E_0=0.5$, and label $j=0,\ldots,K-1$ has **total pair energy**
$$
 E_j=E_0+\Delta_j,\qquad \Delta_j=[j-(K-1)/2]\,h,\qquad h=0.2/K.
$$
Thus the end-to-end span is $15h$, and $Kh=0.2$. Times are inverse energies. Start with no pairs. Each fermion has a dedicated boson partner. With exact matching and no scattering the pair operators act as fermions on the accessible states. This is a split band of energies. The same real vector $u=\mathbf 1/\sqrt K$ couples at every contact.

Let $D=\mathrm{diag}(\Delta_j)$ and $V=|u\rangle\langle a|+|a\rangle\langle u|$ on one donor and the band, absorbing a sign into the donor. For equal start spacing $S$ and pulse duration $0<\tau\le S$ the one-particle step, with the common energy removed, is
$$
 F=[1\oplus e^{-i(S-\tau)D}]\,e^{-i[\tau(0\oplus D)+\theta V]} .
$$
A final idle period leaves the measured probabilities unchanged. Zero duration denotes the fixed-area impulse limit. This limit requires unbounded peak strength. For a fresh donor and incoming composite covariance $C$, the outgoing covariance is the shell block of $F(1\oplus C)F^\dagger$. If $A$ is the shell block of $F$, unitarity gives
$$
 I-C_{\rm out}=A(I-C)A^\dagger,\qquad
 \mu=K-\|A^K\|_{\rm F}^2 .
$$
Here $\mu$ is the mean final number of pairs. Each pulse retains the reverse amplitude and all shell phases. With $r$ the conversion probability of one donor on the empty shell, the singular values of $A$ are 1 repeated $K-1$ times and $\sqrt{1-r}$. Thus $1-(1-r)^K\le\mu\le Kr$ by the product and arithmetic mean bounds on the final squared singular values. For $\theta\le\pi/2$ and $\theta\ge0$, $r\le\sin^2\theta$. The angle $\arccos|p|$ of the initial donor amplitude changes at rate at most $\theta/\tau$ by the donor equation and unitarity.

## Counts and energy

Put $T=2\pi/(Kh)\simeq31.416$. At $S=T$ the impulse directions $e^{ijTD}u$ in the interaction picture are orthonormal by the finite Fourier sum. The impulse mean is $K\sin^2\theta$. For simultaneous ordered impulses with no intervening evolution it is $1-\cos^{2K}\theta$.

The table gives numerical matrix exponentials. The last two columns concern the whole sequence at $\theta=\pi/2$. The two angles use the same band and times.

| $S/T$ | $\tau/T$ | Mean, $\pi/64$ | Mean, $\pi/2$ | Work standard deviation | Probability of nonzero work |
|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0.038522 | 16.000000 | 0 | 0 |
| 1 | 0.1 | 0.038417 | 15.981431 | 0.010567 | 0.018428 |
| 1 | 0.5 | 0.036018 | 15.626949 | 0.043985 | 0.320857 |
| 1 | 1 | 0.029827 | 14.711200 | 0.073511 | 0.744743 |
| 1/4 | 0 | 0.038405 | 3.175994 | 0.077119 | 0.968687 |
| 1/4 | 0.1 | 0.038300 | 3.496501 | 0.077052 | 0.968815 |
| 1/4 | 0.25 | 0.037759 | 3.948501 | 0.075693 | 0.968602 |
| 1/16 | 0.0625 | 0.038044 | 1.279479 | 0.059209 | 0.978685 |

The two rows at $\tau/T=0.1$ keep pulse area, peak strength and duration fixed. With strong pulses the shorter separation leaves about 12.50 donors occupied on average, compared with 0.019 for the longer separation. At $S=T/4$ making the pulse longer at fixed area actually increases the strong-pulse yield over the sampled durations.

### Where the work goes

Turn off the interaction at both measurement endpoints. A run that ends with measured pair occupations $n_j$ has $K-\sum_j n_j$ remaining donors. The initial free energy is $KE_0=8$. The final energy change is
$$
 W=E_0(K-\textstyle\sum_j n_j)+\sum_j E_j n_j-KE_0
 =\sum_j\Delta_j n_j .
$$
Let $J$ reverse the shell labels and negate the donor. Conjugation by $J$ negates the real generator in the rotating frame during each contact and idle period. The propagator therefore satisfies $JF^*J=F$ with entrywise conjugation. Starting from the empty shell gives reversal symmetry of every occupation probability and $W$ has the same law as $-W$. In particular **mean work vanishes**, even after each complete contact. The fluctuations can still be substantial.

Switching on costs zero in expectation because each donor starts uncorrelated with the band. Switching off costs $-(\theta/\tau)\langle V\rangle$ evaluated just before release. The sum agrees with $\mathrm{tr}(DC)$, including when symmetry is broken. For example adding $+h/2$ or $-h/2$ to every detuning at $S=T$, $\tau=T/2$, $\theta=\pi/2$ gives the same mean count 15.611009 and opposite mean works of magnitude 0.091009.

The endpoint work distribution follows from the composite fermion occupation determinant,
$$
 \mathbb E\,e^{itW}=\det[I+(e^{itD}-I)C].
$$
Fourier inversion on 256 points covers every attainable signed sum in units $h/2$ without aliasing. These are endpoint energy statistics. Measuring each switch separately could disturb the amplitudes. The time-dependent source, its ability to handle fluctuations, the fixed spectral weights and a fresh donor at each contact are inputs.

## Why the leading timing correction is uniform

For this section set $\theta=\pi/2$ and use the centered band. Let $P=uu^\dagger$ and $\sigma^2=u^\dagger D^2u$. The empty-shell donor amplitude is even in $\tau$ by reversal of the band. Expanding the propagator twice in $\tau D$, the intermediate vector $Du$ is orthogonal to $u$. For the full exchange angle the amplitude at zero duration vanishes. Its quadratic coefficient is
$$
 -\langle a|\int_0^1dt\int_0^t ds\ e^{-i(1-t)\theta V}(0\oplus D)
 e^{-i(t-s)\theta V}(0\oplus D)e^{-is\theta V}|a\rangle
 =\sigma^2\int_0^1dt\int_0^t ds\,\sin[\theta(1-t)]\sin(\theta s)
 =\sigma^2\frac{1-\pi/4}{(\pi/2)^2}.
$$
The miss probability is therefore quartic.

For a pulse beginning at zero, remove free evolution from its shell block by multiplying on the left by $e^{i\tau D}$. Call the result $A_I(\tau)$. At zero duration it is $I-P$. The derivative of the uncorrected block is the integral of
$-i[I+(\cos((1-t)\theta)-1)P]D[I+(\cos(t\theta)-1)P]$
over $0\le t\le1$. Using $PDP=0$ gives
$$
 A_I'(0)=i[(1-2/\pi)PD-(2/\pi)DP].
$$
For a pulse starting at $t_j=jT+b_j\tau$ conjugate $A_I$ by $e^{it_jD}$. Allow arbitrary fixed real $b_j$ and sufficiently small positive $\tau$ to avoid overlap. In the basis $e^{ijTD}u$, let $\widetilde D$ represent $D$. At zero duration the $j$th block erases coordinate $j$. Hence the ordered product $B$ vanishes. In its derivative only terms on or above the diagonal can survive, since factors on the left erase later rows and those on the right erase earlier columns. The diagonal is zero. In position $i<j$ the derivatives of pulses $i,j$ contribute respectively $1-2/\pi+b_i$ and $-(2/\pi+b_j)$, both multiplied by $\sqrt{-1}\,\widetilde D_{ij}$.

Put $a_*=1-4/\pi$ and $w_l=|\widetilde D_{0l}|^2$. The matrix of squared magnitudes is circulant, with $w_l=h^2/[4\sin^2(\pi l/K)]$ for $1\le l<K$ by differentiating the finite geometric sum. Thus
$$
 K-\mu=\tau^2\sum_{i<j}w_{j-i}(a_*+b_i-b_j)^2+O(\tau^3).
$$
At unchanged timing the coefficient is $K\sigma^2 a_*^2/2$. To minimize the quadratic form choose $b_j=2a_*j/K$. Every gradient component vanishes because $w_l=w_{K-l}$ while $a_*(1-2l/K)$ changes sign under $l\mapsto K-l$. Equivalently, the sum of these weighted residuals for lags $1$ through $j$ equals that for lags $1$ through $K-1-j$. All weights are positive, so only common translation leaves the minimizer undetermined. For $K\ge3$ a zero deficit coefficient would require incompatible pairwise differences.

The resulting **leading-order optimum among these start-time shifts** is
$$
 S=T+\frac{2(1-4/\pi)}{K}\tau .
$$
For 16 labels the coefficient decreases from 0.00198315 to 0.00121395. At $\tau=T/2$ the retimed mean is 15.801674 and the work standard deviation is 0.025435. These last two numbers use the full matrix exponential. Exact optimality at finite duration or among other pulse shapes is open.

## Checks

Run **OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B finite.py** with NumPy and SciPy. The program compares the shell recursion with a separate eigendecomposition retaining all donor orbitals, compares the work variance with the full occupied-subspace contraction, checks mirror symmetry and both offset signs, and tests the derivative for uniform and nonuniform timing shifts by centered differences. The script prints duty as $\tau/S$ for $S>0$. The table uses $\tau/T$ to show comparisons at equal physical duration. Values below $10^{-12}$ in magnitude are displayed as zero in the centered output. The tabulated numbers are floating-point checks. The model omits expansion, independent scattering of the two daughter particles and the physical mechanism setting the source times.

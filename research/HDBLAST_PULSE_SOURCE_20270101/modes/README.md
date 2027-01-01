# Do scalar waves grow while the background oscillates?

Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted numerical supplement

[Main study](https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_IGNITION_20270101) · [Equations](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/model.md) · [Solver](modes.py) · [Crossings](crossings.csv) · [Final spectrum](bands.csv)

**Yes, in a linear test on the prescribed expanding shell.** At the sampled zero crossings the most amplified wave gains a factor of about **40** in mean energy in the reference run. The narrower potential reaches about **18,865**. Even a wave introduced late enough that the potential has positive second derivative throughout its subsequent motion can gain energy.

The size of the initial disturbance matters. With one explicit normalization of a finite band of waves, the peak band energy at these samples is only $4.70\times10^{-8}$ of the homogeneous scalar energy for the reference run and $8.27\times10^{-5}$ for the narrow run. This test leaves the [long homogeneous continuation](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/tail.md) conditional. It cannot rule out fragmentation.

From the last sampled crossing through time 500, a [continuous energy estimate](decay.md) limits each wave to at most 1.22 times its energy at that crossing multiplied by the damping factor. This bound uses numerical premises on the background. The [arithmetic check](decay.py) reads those premises from the table.

![Transfer gain versus initial momentum after 256 half-cycles and energy in the selected band relative to the homogeneous scalar. The narrow run amplifies more strongly.](transfer.svg)

## Background and test field

Take the critical tension $B=1$. Use the [direct constraint method](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/audit.md) from launch with the same potential, impulse and drag. The independent program in this directory integrates the background alongside the waves. It does not interpolate the archived history. Set $N=\log(R/2)$, $v=\dot\phi$, $S=v^2/2+U(\phi)$, $\rho=S+r$ and

$$
U(\phi)=D\tanh^2(\phi/f),\qquad
M^2=U''(0)=2D/f^2,\qquad
H=\sqrt{\rho(2+\rho)+m/R^4-R^{-2}} .
$$

Here $m$ is the mass on one bulk side, $M$ is the small-oscillation frequency, $r$ is radiation density and a dot denotes shell proper time. Both examples start at $R=2$, $m=8$, $\phi=v=r=0$ and use $D=0.1$, drive duration $0.05$ and drag $\Gamma=0.05$. Let $t_0$ be the first descending zero of $\phi$ after the first accelerating interval. Index subsequent zeros by $i=1,\dots,256$. Consecutive zeros are half an oscillation apart.

| Example | Impulse $A$ | Width $f$ | $M$ | $t_0$ | $N_0$ | $t_{256}$ |
|---|---:|---:|---:|---:|---:|---:|
| Reference | 0.552 | 0.05 | 8.9443 | 142.03447 | 64.66239 | 232.53501 |
| Narrow | 0.516336 | 0.03 | 14.9071 | 136.65165 | 62.28611 | 191.26760 |

The metric, damping coefficient and radiation evolve as prescribed by the homogeneous calculation. Set their perturbations to zero and omit stochastic forces. A field perturbation $X$ with physical momentum $p(t)=p_0\exp(N_0-N)$ then obeys

$$
\ddot X+g\dot X+[p^2+U''(\phi)]X=0,\qquad
g=3H+\Gamma,\qquad U''=M^2(1-z^2)(1-3z^2),\quad z=\tanh(\phi/f).
$$

The wave numbers on a closed three-sphere give $p=\sqrt{n^2-1}/R$ with integer $n$. By $t_0$ the radius exceeds $10^{27}$ in both examples. We use a continuum of large $n$ and sample $x=p_0/M$ from $1/8$ to $2$ in steps of $1/128$. These short waves are initialized near the end of accelerated expansion. Extrapolating them all the way back to launch would require extremely large momenta.

A periodically changing $U''$ can amplify disturbances of the same field, a process called self-resonance. [Del-Corral](https://arxiv.org/abs/2406.04017) treats a related perturbation equation with gravity in attractor models. [Gu, Zhang, Shu and Liu](https://arxiv.org/abs/2602.07972) investigate linear resonance and nonlinear evolution in a deformed potential. Here the damping and amplitude change during the measurement. We compute the response over a finite interval without assuming exact periodicity.

## Separating growth from dilution

At a zero of $\phi$ the instantaneous frequency $\omega_i=\sqrt{M^2+p_i^2}$ is positive. In coordinates $b_i=(\sqrt{\omega_i}X_i,\dot X_i/\sqrt{\omega_i})$ the wave energy is $\omega_i\|b_i\|^2/2$. Propagate both unit directions. Write the resulting map as

$$
 b_i=\sqrt{d_i}\,T_i b_0,\qquad
 d_i=e^{-3(N_i-N_0)-\Gamma(t_i-t_0)},\qquad
 G_i=\tfrac12\operatorname{tr}(T_i^T T_i).
$$

The original Wronskian decays by $d_i$. The two changes of coordinates have unit determinant, hence $\det T_i=1$. For a uniform initial phase at fixed initial energy the mean energy ratio and its value relative to the homogeneous field are

$$
 P_i=d_i\frac{\omega_i}{\omega_0}G_i,\qquad
 Q_i=P_i\frac{S_0}{S_i}.
$$

$G_i$ removes friction and the frequency ratio. $P_i$ includes both. $Q_i$ can grow even as the physical energy falls, because the homogeneous scalar also decays. The table lists separate maxima over the sampled modes and zeros. Parentheses give the maximizing half-cycle index where shown.

| Quantity | Reference | Narrow |
|---|---:|---:|
| Physical energy gain $P_i$ | 40.44 (13) | 18,865 (35) |
| Initial $p_0/M$ maximizing $P_i$ | 0.52344 | 0.57031 |
| Relative energy gain $Q_i$ | 2,560 (123) | 2,225,642 (133) |
| Transfer gain $G_i$ | 3,580 (119) | 3,373,306 (128) |
| Control $G_i$ | 1.00667 | 1.00233 |
| Largest $P_i$ at the last sample | 0.01871 | 186.58 |

The control replaces $U''(\phi)$ by $M^2$ in the wave equation only. Both calculations use the same expanding background. The strong response near half the field mass depends on the variation of $U''$.

### Is negative curvature of the potential necessary?

Restart with fresh unit directions at the first zero $j$ with $S_j<D/3$. After the drive, $\dot S=-(3H+\Gamma)v^2\le0$. Hence $z^2=U/D\le S/D<1/3$ from then on and $U''>0$ as long as expansion continues. The restart uses the measured $T_i T_j^{-1}$, $d_i/d_j$ and the frequency and scalar energy at $j$. It retains the same set of comoving modes.

| Example | Restart $j$ | $S_j$ | Largest physical gain | Largest relative gain |
|---|---:|---:|---:|---:|
| Reference | 2 | 0.030275 | 3.631 | 108.3 |
| Narrow | 4 | 0.029154 | 56.98 | 2,618 |

Thus significant growth survives after excluding the part where a negative $U''$ could make $p^2+U''<0$.

## Putting a scale on the waves

Choose a classical phase ensemble with initial mean energy $\omega_0/(2L)$ per physical oscillator in a finite band, where $L$ is the bulk length. Use the [conditional cold calibration](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/ruler.md) and [narrow example](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/scan.md), with $\ell=\bar M_4 L$ equal to $1.355730\times10^6$ and $2.245527\times10^6$ respectively. The initial density of modes is $p_0^2dp_0/(2\pi^2 L^3)$ and the homogeneous scalar energy density at crossing $i$ is $6\bar M_4^2 S_i/L^2$. The band energy divided by that density is therefore

$$
 F_i=\frac{M^4 d_i}{24\pi^2\ell^2 S_i}
 \int_{1/8}^{2} x^2\frac{\omega_i}{M}G_i(x)\,dx .
$$

$P_i$ already includes the dilution of the squared amplitude. Applying a second volume factor would double count dilution. This finite-band prescription makes the input strength explicit. No vacuum subtraction or quantum particle count is implied.

To test sensitivity to initial conditions, also choose a leading Wentzel–Kramers–Brillouin (WKB) pair at $N_s=N_0-b$ for $b=0,1,2$. With $\omega^2=p^2+U''$ evaluated at preparation, use

$$
 X_s=\frac{u}{\sqrt{\omega_s}},\qquad
 \dot X_s=\sqrt{\omega_s}\,v_s-
 \tfrac12(g_s+\dot\omega_s/\omega_s)X_s .
$$

Here $u,v_s$ label the two initial quadratures with equal variance. The amplitude derivative follows from $e^{-\int g\,dt/2}/\sqrt{\omega}$. For $b>0$ propagate this pair to $t_0$ and include the initial momentum measure factor $e^{3b}$. The exact mode equation is integrated even when $\omega^2$ changes sign. The maximum starting indicator $|\dot\omega|/\omega^2$ over the grid drops from 0.203 to 0.056 for the reference case and from 0.101 to 0.033 for the narrow case when moving from one to two e-folds earlier. The prescription is a sensitivity test of the state, with no controlled adiabatic expansion through the subsequent oscillations.

| Peak band / homogeneous scalar at sampled zeros | Reference | Narrow |
|---|---:|---:|
| Uniform phase at $t_0$ | $4.6994\times10^{-8}$ | $8.2687\times10^{-5}$ |
| WKB pair at $t_0$ | $4.8749\times10^{-8}$ | $8.4703\times10^{-5}$ |
| WKB pair one e-fold earlier | $1.5486\times10^{-7}$ | $2.3506\times10^{-4}$ |
| WKB pair two e-folds earlier | $1.3883\times10^{-7}$ | $2.1074\times10^{-4}$ |

For fixed input energy per mode at $t_0$, the best single-phase gain replaces $G_i$ by the larger eigenvalue $G_i+\sqrt{G_i^2-1}\le 2G_i$. Even perfect phase selection can at most double the first row for this same spectral weight. Changing the input spectrum or adding ongoing forcing changes the comparison.

The metric and bath can feed back on perturbations. A friction term alone cannot fix the noise of an open quantum system. Modes in this calculation can have $pL$ above unity when momentum is expressed in physical units, so the wall description itself needs a short-distance completion. The scan has no information about unsampled momenta, peaks between the recorded zeros or the formation of localized objects. Nonlinear evolution with a specified state, bath and gravity would be needed to decide whether the field stays homogeneous.

## Reproduction

Run **python3 -IB modes.py** from this directory. The script recomputes both launches and checks the tables. Add **--write** to replace them. Tested with Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. The optional **python3 -IB plot.py** rebuilds the figure with Matplotlib 3.10.8.

* [crossings.csv](crossings.csv) records 257 samples per example. The columns beginning with “peak” refer to the maximum of $P_i$ and $Q_i$ at that zero. The “late” columns refer to the restart with zeros as placeholders before it. The momentum label always refers to $t_0$. At an initialization with all gains equal the maximizing momentum is arbitrary.
* [bands.csv](bands.csv) records the spectrum at crossing 256. The column “relative” is $Q_{256}$ and “late_relative” uses the positive-curvature restart.
* The coarse run evolves $X$ directly with DOP853, relative tolerance $2\times10^{-10}$ and 120 momentum panels. The fine run uses $Y=X/\sqrt d$, whose frequency squared is $p^2+U''-g^2/4-\dot g/2$, relative tolerance $2\times10^{-12}$ and 240 panels. Both runs use Simpson quadrature and start from the same high-accuracy background calculation. The largest determinant defect was below $6.1\times10^{-8}$. On shared momenta the final gain ratios changed by less than $3\times10^{-9}$ in relative terms. The largest relative change of the band integrals at the recorded zeros was below $5.5\times10^{-5}$. These are numerical comparisons, with no rigorous enclosure of continuum maxima.

The [study license](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/LICENSE) covers this supplement.

# What must be present if the initial state is unknown?

**For each of 12 selected field intervals the charged field must carry more than $6.25\times10^{-6}$ comoving energy at one or both ends.** This bound is independent of the incoming occupations and phases. The two energies are measured above the respective instantaneous vacua. We use the stored electric fields as external inputs. The shell simulations that supplied them used a kinetic source. They did not solve the Dirac equation.

## A comparison that needs no vacuum reset

Use the [local Dirac equations](cone.md) with no spatial propagation. At one momentum let $C_i$ be any initial one-body covariance with $0\le C_i\le I_4$ and let $C_f=W C_i W^\dagger$ for the unitary propagator $W$. Let $P_j$ denote the negative-energy projector at endpoint $j$. With the Hilbert–Schmidt norm,
$$
 w_j=\omega_j\operatorname{tr}\big[(1-P_j)C_j+P_j(1-C_j)\big]
 \ge\omega_j\|C_j-P_j\|^2 ,
$$
since $C_j^2\le C_j$. Here $D_j=\langle\int w_j\,d\nu\rangle$ even when $\operatorname{tr}C_j\ne2$. The triangle inequality followed by weighted Cauchy–Schwarz gives
$$
 w_i+w_f\ge\frac{\omega_i\omega_f}{\omega_i+\omega_f}
           \|W P_i W^\dagger-P_f\|^2 .
$$
The state on the right is only a comparison state. The incoming state need not be a vacuum, even at a single momentum.

Choose the longitudinal axis along the **net local impulse** of length $L$ over the interval, translating the momentum origin to the initial kinetic zero. Write initial longitudinal momentum as $-x$, with $\delta L\le x\le(1-\delta)L$ and $\delta=.01$. Then $h=x(L-x)/L$ is a lower bound on the harmonic weight above. Both endpoints have identical transverse momentum of magnitude $u\le U=.22$. Put $\rho^2=.082+U^2$, using $\mu^2<.082$.

Replace $P_i,P_f$ by longitudinal projectors $Z_+,Z_-$ respectively. As in [the rotating case](cone.md), the errors in operator norm are at most $\rho/(2x)$ and $\rho/(2(L-x))$. In four dimensions the sum of Hilbert–Schmidt errors is at most $\rho(1/x+1/(L-x))$. The ideal squared distance is $2\|Z_+ W Z_+\|^2$ by the equal ranks. Retain both squared diagonal moduli in this block.

Let $B$ bound the transverse excursion of the impulse on this interval. This symbol denotes a momentum here. Put $S=(1-2\delta)L$. The geometric mean of $h$ on the trimmed interval is at least $L/\mathrm e^2$ by integrating the logarithms of $x$ and $L-x$. Apply the matrix logarithmic estimate of [section 4](cone.md) in $x$ with transverse azimuth averaging, then integrate the disk. Set $G=0$ where $L=0$. For $L>0$ the result for the squared ideal norm weighted by $h\,q^2 d^3p/(2\pi)^3$ is at least
$$
 G=\frac{q^2 L S^2}{2\pi^3\mathrm e^2 T}
 \exp[-\pi T(.082+B^2)/S]\big(1-\exp[-\pi T U^2/S]\big).
$$
The integral before evaluating the disk increases with $L$ and decreases with duration $T$. The squared error has integral at most
$$
 \mathcal E=\frac{q^2 U^2\rho^2}{4\pi^2}\log\frac{1-\delta}{\delta}
$$
because $h(1/x+1/(L-x))^2=1/x+1/(L-x)$. Thus the sum of the comoving endpoint energies obeys
$$
 D_i+D_f\ge\left\langle(\sqrt G-\sqrt{\mathcal E})_+^2\right\rangle .
$$

## Applying the bound to recorded waves

Use the four main histories in [paths.npz](paths.npz) of the [previous edition](https://doi.org/10.5281/zenodo.25141685). Each step has conformal duration $\Delta s\,(1/\alpha_j+1/\alpha_{j+1})/2$. Interpolate $y_3,y_{12},\alpha$ linearly in this conformal coordinate. These conventions define exact test fields for the stored binary numbers. They do not enclose the entire family of paths consistent with sampling errors.

Take the first three sampled maxima of $y_{12}$ between $s=400000$ and 570000 for each history, with endpoints at the listed centers plus and minus 4800. This selection was exploratory. Each window has $9600\le T<9601$. Let $I,J$ be the respective integrals of $y_3,y_{12}$ in the window. Then $|I|<1$, $115<J<116$. The [profile magnitudes](cone.md) give $L\ge\beta J-l|I|$. For the transverse error subtract $(y_{12}/J)$ times the net impulse from the instantaneous field. The remainder is along the long wave and integrates to zero. Hence
$$
 B\le\frac{l}{2}\int |y_3-(I/J)y_{12}|\,d\eta .
$$
The factor one half follows from the return to zero. This construction avoids charging the full long-wave impulse as a transverse deflection.

Use all angles but only $t_h\in[.8,1]$, in 400 equal bins. In each bin use the smallest $\beta$ and largest $l$. The full set of translated cylinders fits in any canonical ball with $K\ge10^6$. Indeed each coefficient is smaller than .04 in magnitude before each observation, $\alpha>.99998$, $s<750000$, $l+\beta<5$ and $L<400$.

The [checker](windows.py) uses rational knot arithmetic and bounds the absolute integral by trapezoids of absolute values. It charges the discarded part of $I/J$ using positive $y_{12}$. It rounds square roots outward and bounds $\exp(-v)$ from below using $(1-v/2^{20})^{2^{20}}$ for $0\le v\le2^{20}$ with downward rounding. The disk factor exceeds $31/32$. The entries are lower bounds on **the sum** in units of $10^{-6}$, rounded down.

| Incident history | Centers in $s$ | Peaks together | Peaks apart |
|---|---|---|---|
| 0 | 431760, 491760, 549360 | 12.79, 12.89, 12.56 | 12.79, 12.90, 12.85 |
| 1 | 424560, 480960, 536640 | 12.71, 12.84, 12.58 | 12.71, 12.85, 12.82 |

A calculation on the same inputs and with the same local Hamiltonian that falls below the bound at both ends would fail a quantitative consistency test. The result gives no positive lower bound on $D_f-D_i$. Adding the rows as repeated injections would count energy already present.

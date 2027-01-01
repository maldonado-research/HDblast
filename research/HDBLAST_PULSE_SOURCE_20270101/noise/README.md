# Can a short force correlation change which launches pass?

[Ignition histories](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/scan.md) · [Recalibrations](fits.csv) · [Critical values](limits.csv) · [Replay](test.py)

**The central launch still passes both geometric tests when thermal kicks are added to the cold estimate.** The inferred bulk length increases. For a neighboring launch at $A=.516348$, a force correlation time of just 0.1 e-fold changes the outcome when the initial variance is held at its cold value. Evolving the initial perturbations with drag changes the outcome again.

This is a test of how one chooses the length. It models a massless spectator with parameters frozen at horizon crossing. Applying its variance to the rolling field is a hypothesis. The calculation supplies neither a primordial spectrum for the coupled system nor a fit to observations.

## What moves when the variance changes?

Keep the three $f=.03$ histories with $D=.1$ and $\delta=\Gamma=.05$. Impulse $A$ controls the force during launch. Integrate the same scalar, gravity and radiation equations as in the [background study](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/model.md). In each history calibrate $\ell=\bar M_4 L$ to a reference power $A_0=2.1\times10^{-9}$ at $k_*=.05$ per Mpc. Repeat the pivot search every time the length changes.

The [entropy convention](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/ruler.md) gives today's radius $\mathcal R_0=C\sqrt{\ell}$ with $C$ fixed by the thermal interpretation of each radiation cut. At fixed observed wavenumber two tests favor increasing $\ell$,

$$
K=\frac{(c/H_0)^2}{C^2\ell}<.001,\qquad
\chi_h=\frac{p_{\rm launch}(k_h)}{M_5}=\frac{k_h C}{2\ell^{1/6}}<1,
\qquad k_h=.20\ {\rm Mpc}^{-1}.
$$

Here $K$ is the present curvature magnitude and $M_5^3=\bar M_4^2/L$ supplies a trial momentum scale. Use $H_0=70$ km/s/Mpc. The second test assumes the spatial mode was present at launch. The stochastic calculation itself only prepares a mode later, at $X=p/H_{\rm phys}$ equal to 2 or 5. These are separate assumptions.

For the central launch $A=.516336$, the fitted lengths and the local logarithmic slopes of the test spectra are

| Spectator prescription | $X$ | $L$ in $10^{-28}$ m | $10^3 K$ | $\chi_h$ | $n_{\rm test}$ |
|---|---:|---:|---:|---:|---:|
| Cold estimate | — | 1.820 | .8062 | .8796 | .96165 |
| Cold estimate plus white kicks | 2 | 2.479 | .5917 | .8354 | .96598 |
| Cold estimate plus white kicks | 5 | 3.293 | .4455 | .7968 | .96813 |
| Evolved initial field plus white kicks | 2 | 2.502 | .5862 | .8341 | .96592 |
| Evolved initial field plus white kicks | 5 | 3.243 | .4524 | .7989 | .96830 |
| White kicks alone | 2 | 1.494 | .9819 | .9090 | .97125 |

These are alternative calibrations of one input. The changes in $n_{\rm test}=1+d\ln A_{\rm test}/d\ln k$ are a warning about the choice of initial state and noise. At $X=5$ the starting momentum has $pL=XH\simeq2.29$, which exceeds the inverse bulk length in energy units. Even $X=2$ starts close to that scale at $pL\simeq.916$.

## A soluble model for finite correlation time

Use dimensionless $H$ and $\Gamma$ from the history. In a local de Sitter comparison set $u=H_{\rm phys}(\tau-\tau_i)$, $x=Xe^{-u}$ and $2\nu=3+\Gamma/H$. Measure the field amplitude per logarithmic wavenumber in units of $H_{\rm phys}/(2\pi)$. For $Y=T/H_{\rm phys}$ take the test equation

$$
F''+2\nu F'+x^2 F
=\sqrt{4z(\Gamma/H)Y}\, x^{3/2}\eta(u),\qquad
\langle\eta(u)\eta(w)\rangle=\frac{\exp(-|u-w|/\lambda)}{2\lambda}.
$$

Primes here mean $d/du$. The force is independent of the initial field. The factor $x^{3/2}$ accounts for proper volume at each time. The kernel has unit area on the line. At $\lambda=0$ use a delta function, giving the earlier local thermal variance for $z=1$. We vary $z$ as a multiplier of the variance. Test $\lambda=.1$ and $\lambda=1/Y$, the latter corresponding to a physical correlation time $1/T$ in natural units. The noise has its stationary variance at $u=0$ and drives the field only for $u\ge0$.

This variation keeps damping local. A microscopic equilibrium model would have to relate the frequency dependence of damping to the noise and specify their quantum state. Here changing only the covariance isolates one uncertainty. The ansatz leaves out fluid perturbations, gravity, potential curvature, nonlocal bulk response and evolution of the background during the noise interval.

The late field response to an initial velocity impulse at $x$ is

$$
 b(x)=2^{\nu-1}\Gamma_{\rm E}(\nu)x^{-\nu}J_\nu(x).
$$

This follows from the homogeneous solutions $x^\nu J_\nu(x)$ and $x^\nu Y_\nu(x)$, where $J_\nu,Y_\nu$ are Bessel functions and $\Gamma_{\rm E}$ is Euler's gamma function. The late response to unit initial displacement is $a(x)=2\nu b(x)+xb'(x)$, with this derivative taken in $x$. Thus the deterministic late field is $a(X)F_i+b(X)F'_i$.

We use three choices for the deterministic variance $S$ relative to the cold estimate.

* **add** keeps $S=1$ and adds the kick variance independently.
* **damped** starts a free massless positive-frequency de Sitter mode at finite $X$. Up to phase $(F_i,F'_i)=(1-iX,-X^2)$. Evolving these data with drag gives $S=(a-X^2b)^2+X^2a^2$. The zero-drag limit is one.
* **kicks** sets $S=0$ to isolate the stochastic term. Vanishing initial field and velocity variances are a classical control and would violate a quantum uncertainty bound.

For the noise, put $g(u)=x^{3/2} b(x)$ on $u\ge0$ and zero before. Its contribution is proportional to

$$
I_\lambda=\int_0^\infty\int_0^\infty g(u)g(w)
 \frac{e^{-|u-w|/\lambda}}{2\lambda}\,du\,dw
=\int_{-\infty}^{\infty}\frac{|\widehat g(\omega)|^2}{1+\lambda^2\omega^2}\frac{d\omega}{2\pi}.
$$

For fixed $X>0$ this decreases strictly from $I_0=\int_0^X x^2 b(x)^2 dx$ to zero as memory increases. This remains true when the response changes sign. A useful evaluation avoids an oscillatory integral. Expand $b(Xe^{-u})=\sum_j d_j e^{-2ju}$ with $d_0=1/(2\nu)$ and $d_j=-d_{j-1}X^2/[4j(\nu+j)]$. Integrating over $u\ge w$ and doubling gives

$$
 I_\lambda=X^3\sum_{j,h\ge0}
 \frac{d_j d_h}{[3+2(j+h)][1+\lambda(3/2+2j)]}.
$$

The series converges absolutely for the finite $X$ used here. At $X=2$, $\lambda=.1$ retains about $90.0\%$ of the white variance. At $X=5$ it retains $97.3\%$.

## Recalibration and the geometric boundary

At each trial crossing $N$ use $R=2e^N$, $RH=k_*C\sqrt{\ell}$ and the local state $(H,v,r)$, with $v=d\phi/dt$ and $r$ the radiation density in wall units. Set $Y=(180r/(\pi^2 g_\rho))^{1/4}\sqrt{\ell}/H$ with $g_\rho=106.75$. The same time-shift approximation is applied to each variance,

$$
 D_\lambda=4(\Gamma/H)Y I_\lambda,\qquad
 A_{\rm test}=A_{\rm cold}(S+zD_\lambda),\qquad
 A_{\rm cold}=\frac{H^4}{24\pi^2v^2\ell^2}.
$$

The equation $A_{\rm test}=A_0$ implies $Y^4=7.5r(S+zD_\lambda)/(\pi^4 g_\rho v^2 A_0)$. This helps explain why the three nearby trajectories give similar thermal corrections when their local $r/v^2$ and $H$ nearly coincide. Their radii can differ substantially.

The geometric requirements reduce to $\ell>\ell_b$ where

$$
\ell_b=\max\left[\frac{(c/H_0)^2}{.001\,C^2},\left(\frac{k_h C}{2}\right)^6\right].
$$

Compute the crossing at $\ell_b$ once. For a given $X$ the white variance multiplier placing the calibration on this boundary is $z_{\rm eq}=(A_0/A_{\rm cold}-S)/D_0$. For unit strength and $0<z_{\rm eq}<1$ there is exactly one positive memory with $I_\lambda/I_0=z_{\rm eq}$. This is a uniqueness statement about the kernel at the boundary. We locate individual length roots and make no global uniqueness claim for recalibration.

## Which decisions change?

The [cold comparisons](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/scan.md) passed both tests only for the middle of the three launches. With $X=2$ and unit white noise, both prescriptions retaining a field seed pass for all three. The rows below show what happens when the force has a finite correlation time. Each entry gives the recalibrated value of the quantity that sets the larger lower bound on $\ell$. The threshold is one in every result column.

| Impulse | Seed | Quantity | White noise | $\lambda=.1$ | $\lambda=1/Y$ |
|---|---|---|---:|---:|---:|
| .516328 | Cold | $10^3K$ | .74791 | .76795 | .76565 |
| .516336 | Cold | $10^3K$ | .59174 | .60760 | .60577 |
| .516336 | Zero | $10^3K$ | .98194 | **1.05271** | **1.06533** |
| .516348 | Cold | $\chi_h$ | .99625 | **1.00065** | **1.00015** |
| .516348 | Evolved | $\chi_h$ | .99470 | .99902 | .99851 |

At $A=.516336$ the lower bound on length comes from curvature, $\ell_b=1.81027\times10^6$. Retaining the seed leaves room for either finite-correlation test. With kicks alone, the white-noise calibration sits just above the lower limit. A correlation time of $.02633$ e-folds brings that classical control to equality.

At $A=.516348$ the lower bound comes from launch momentum, $\ell_b=2.99107\times10^6$. For $X=2$ the critical memory is $.08469$ e-folds with the cold seed and $.12384$ with the evolved seed. The exploratory rule $1/T$ gives about $.088$ e-folds, between the two. A change of less than a percent in the inferred momentum moves the case across the threshold. There is no reason to assign physical significance to distinctions this small without a microscopic preparation and transfer model.

## Reproduction and checks

Run the following from this directory in the repository or the supplement with Python 3.11 or later. Only the standard library and the accompanying ignition study are required.

    python3 -IB test.py

The default replay reads the two CSV files and checks them against the calculation. The optional flag `--write` replaces the local tables. The program reintegrates each launch at two step sizes and recalibrates the 66 cases. It brackets a root in $N$ within .8 e-folds of the cold crossing. The same length is then held fixed while the slope is taken with a five-point stencil of step .02 in $\ln k$. The force correlation rule, strength and $X$ stay fixed as prescriptions for each neighboring mode. A value of $X=0$ in the cold row marks the absence of a force calculation. The tensor ratio column uses $2H_*^2/(\pi^2\ell^2 A_0)$ as a four-dimensional vacuum estimate.

The nine rows of [limits.csv](limits.csv) show the two length bounds, their maximum, and the equality tests. A negative variance multiplier means the seed alone already exceeds the target power at the boundary. A value above one means unit white noise supplies too little. In either case the memory column reads NA. The reported starting value of $X$ for equality solves the unit white-noise condition in $0<X\le5$, or reads zero if the seed at $X=0$ already suffices. Values far from the crossing regime are formal extrapolations.

* The coarse run reproduces the earlier cold scan. Halving the background step changes the recalibration entries by less than $1.2\times10^{-6}$ relative. The critical multipliers change by less than $1.4\times10^{-5}$ in absolute value. The largest relative change among the other boundary entries is below $3.6\times10^{-4}$, in a formal long-memory case.
* For $X=2,5$, the white response agrees with the ignition study's Simpson integration to within $10^{-9}$ relative. An independent fourth-order integration evolves the covariance of $(F,F')$ and, for positive memory, its two cross-covariances with a stationary Ornstein–Uhlenbeck force. It uses 4,096 and 8,192 steps over 17 e-folds. For zero drag and for $\Gamma/H=.05/.45824$, the deterministic, white and $\lambda=.1$ results agree with the series within $3\times10^{-9}$ relative in the tested cases.

These checks concern numerical implementation within the chosen model. The independent force model does not enforce the full wall and bulk perturbation constraints.

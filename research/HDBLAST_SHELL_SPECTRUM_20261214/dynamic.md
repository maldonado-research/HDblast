# A shallower descent with the same incoming pulse

**The shell can expand much farther without replacing its entire stress at the bounce.** Reduce the slope of the scalar potential after its crest. At one choice, the two examples give about 42.5 e-folds before the end of accelerated expansion. Very little energy then resides in the wave channel. Adding an explicit coupling to a radiation fluid gives about 44.2 e-folds followed by radiation domination. Both modified histories pass an illustrative size test. Explaining the primordial fluctuations remains an important obstacle.

These are exploratory numerical examples selected after the [short bounces](afterturn.md) and the [constant-pressure control](cosmology.md). We have no likelihood for the parameters. We do not claim that the new coupling follows from the higher-dimensional pulse.

## 1. Separate three effects

**Launch.** Keep the [contact histories](afterturn.md), all returns of the finite channel, reflection amplitude $R=-0.3$, and the same barrier up to the crest at $\phi=D$. The pulse ends below the crest and the source then vanishes. The dynamical field subsequently passes the crest. All parameter choices compared here start with the same state at that crossing for each given input.

**Descent.** Keep the archived [smooth join and quadratic potential](../HDBLAST_FINITE_CHANNEL_20261213/line.py). Change only its parameter $m$ in the first comparison. Beyond the join of width $W$ the potential is

$$
 V=\tfrac12 z^2,\qquad z=\sqrt{2P}-m(\phi-D-W/2),\qquad P=.01272 .
$$

For an indication of the scaling, neglect the curvature, bulk density, kinetic energy, radiation, loss terms and high-density correction during slow roll. On the descending branch $H\simeq z$, $3Hu\simeq mz$ and $\dot z\simeq-m^2/3$. Integrating $H$ from near the crest almost to the minimum gives $N\simeq3P/m^2$. This relies on reaching that regime. It cannot tell whether the initial contraction reverses or whether a bounce survives.

**Energy transfer.** In a second comparison retain the channel and introduce an additional radiation fluid of density $w$, initially zero, with pressure $w/3$. Set $x=\min(1,\max(0,(\phi-D)/W))$ and $\Gamma=g x^2(3-2x)$. Replace $r$ in the total stress by $r+w$, leaving $r$ itself the channel energy density. Add two terms to the system,

$$
 \dot u=\dot u_{\rm original}-\Gamma u,\qquad
 \dot w=\Gamma u^2-4Hw .
$$

The scalar loses $\Gamma u^2$ and the fluid gains exactly that much. The total energy law retains its original form with $3u^2+4(r+w)$ in the work term. The bulk mass law is unchanged with the new total $e$. The coefficient $g$ is in inverse model time. It is a phenomenological choice. The [earlier fluid comparison](https://github.com/maldonado-research/HDblast/blob/0fa5a9465c2712f2779ffbd2ecfb2ce15d49eda2/research/HDBLAST_AFTER_CREST_20261213/control.md) removed the coherent channel and imposed fluid damping from contact. Here the channel still returns energy and the new drag vanishes through the ascent.

## 2. What the scalar changes

We measure $N=\ln(a_{\rm end}/a_b)$ from the minimum to the first downward crossing of $\ddot a=0$ after the shell has grown several e-folds. Equivalently $aH$ has a local maximum there. This endpoint differs from the maximum *radius* used for the short bounces. It does not mark the end of all expansion.

| $m$ | $g$ | $N$ for pulse 0 | $N$ for pulse 1 | $3P/m^2$ without added damping |
|---:|---:|---:|---:|---:|
| .05 | 0 | 15.104 | 15.114 | 15.264 |
| .03 | 0 | 42.509 | 42.525 | 42.400 |
| .02 | 0 | 95.764 | 95.788 | 95.400 |
| .05 | .01 | 15.680 | 15.690 | — |
| .03 | .01 | 44.189 | 44.205 | — |

With $m=.03$ and $g=0$, the fraction $r/e$ is about $1.4\times10^{-54}$ for pulse 0 at this endpoint. The channel force contains the factor $\alpha^{-3}u$ and a delayed term proportional to $\alpha^{-4}$ with $\alpha=a/a_0$. It becomes very weak as the radius grows. The small fraction at this time does not exclude a later decay by another process. [Full results](growth.csv).

## 3. Can the model fill a hot sphere?

For $g=.01$ continue for a further $30/g$ in proper model time. At the cut the added fluid holds over 99.9999% of the shell energy for both slopes and both input histories. The logarithmic change of $a^4w$ between $25/g$ and $30/g$ after the acceleration endpoint is less than $2\times10^{-8}$ in magnitude. These checks concern energy transfer. They do not demonstrate thermal equilibrium.

For a physical comparison, *assume* thermalization into visible radiation by the cut, $g_\rho=g_s=106.75$ and conserved subsequent comoving entropy. Use a trial bulk length $L=10$ nm, the same gravitational normalization as in [the thermal calculation](cosmology.md) and $\rho_{\rm bath}=6\bar M_4^2 w/L^2$ in natural units. Let $R_h(T,K)$ be the radius required by entropy conservation. Define

$$
 \delta=\ln\frac{a_{\rm cut}L}{R_h(T,.01)},\qquad
 K_{\rm implied}=.01\,e^{-2\delta}.
$$

A positive margin $\delta$ passes the size test $K\le.01$. This test fixes the curvature magnitude that the assumed thermal history and present Hubble rate would require. It does not solve for today's matter content or cosmological constant.

| $m$ | $T$ in GeV, rounded | $\delta$ for pulse 0 | $\delta$ for pulse 1 | Size result |
|---:|---:|---:|---:|---|
| .05 | 1,530 | −23.514 | −23.503 | Too small |
| .03 | 1,526 | +4.694 | +4.709 | Passes |

For $m=.03$ the [inferred curvature magnitudes](heating.csv) are $8.37\times10^{-7}$ and $8.12\times10^{-7}$. For $m=.05$ the very large formal values quantify the mismatch. The two slopes give nearly identical temperatures at the cut. It is the much larger spatial volume of the shallower examples that changes the result.

At fixed dimensionless history, fixed thermal degrees and fixed $H_0$, $T\propto L^{-1/2}$ and $K_{\rm implied}\propto L^{-1}$. Thus the size requirement places a **lower limit** on $L$ in this family. The limiting lengths are about $8.37\times10^{-13}$ m and $8.12\times10^{-13}$ m for the two shallower examples. This restricts attempts to raise the inflationary energy scale by decreasing $L$.

## 4. A serious missing ingredient at the primordial pivot

Take the [Planck 2018](https://arxiv.org/html/1807.06209) reference scalar amplitude $A_s\simeq2.1\times10^{-9}$ at $k_*=0.05$ per Mpc in the base cosmology. Use a large-degree continuum approximation to locate the crossing $aH=k_* R_0$ for each example with $m=.03$ and $g=.01$. For pulse 0 at 10 nm this occurs about 31.34 e-folds before the acceleration endpoint. The field speed is $u_*=.00971$ and $H_*=.13356$ in model units.

**Diagnostic only.** Suppose one used a canonical four-dimensional scalar $\Phi=\sqrt{6}\bar M_4\phi$, weakly perturbed in a cold vacuum. The normalization follows by equating its kinetic energy to $\sigma u^2/2$ with $\sigma=6\bar M_4^2/L^2$. Using the usual leading field fluctuation $H_{\rm phys}/(2\pi)$ and time shift $\delta\Phi/\dot\Phi$ would give

$$
 A_{\rm cold}=\frac{H_{\rm phys}^4}{4\pi^2\dot\Phi^2}
 =\frac{H_*^4}{24\pi^2 u_*^2(\bar M_4 L)^2} .
$$

Here $\dot\Phi$ uses physical time and $L$ is expressed in inverse GeV. At 10 nm this gives roughly $9.36\times10^{-55}$ for either input. Even at the two limiting lengths the estimates are only $1.78\times10^{-46}$ and $1.89\times10^{-46}$. [Pivot calculations](pivot.csv). The observed reference power exceeds the latter by a factor above $10^{37}$. Substituting an ordinary cold single-field estimate cannot explain the primordial scalar amplitude in these benchmarks.

The actual model contains dissipation, a second component and extra-dimensional dynamics. If the fluid is already thermal at pivot crossing, its temperature divided by the physical Hubble rate would be about $1.95\times10^{12}$ at 10 nm in natural units. Its perturbations need separate equations. A mean friction term alone does not fix a noise covariance. [Ramos and da Silva](https://arxiv.org/abs/1302.3544) analyze quantum and thermal noise, and a [more recent warm inflation study](https://arxiv.org/abs/2504.02655) computes observables for specific microscopic interactions. Neither calculation supplies the correlations of this model. The numbers above are neither an upper bound on other mechanisms nor a likelihood analysis.

A decisive next test is to compute the scalar curvature and entropy perturbations including the initial spatial correlations of the pulse, fluctuation sources associated with dissipation, and the bulk boundary conditions. Compare the resulting amplitude, tilt, isocurvature fraction and tensor signal with the data using the **same** background and energy budget. The present calculations prescribe spatially homogeneous incident energy and do not explain its coherence or establish the stability of the expanding solution.

## Numerical checks

Times in the tables run from contact. [The solver](dynamic.py) reads the archived pulse, evolves the scalar and the coupled channel by the method of steps with cubic Hermite interpolation of the full outgoing field, and includes the derivative correction from the added drag. The input, cutoff and echoes use separate intervals. In the first part it integrates $H,M$ and the independent energy balance. It checks the sampled Friedmann and energy residuals against $10^{-10}$ in absolute model units.

Switch to proper time at $\ln(a/a_0)=3.5$ or $4$ for the coarse and fine runs. The code then uses the positive square root of the constraint and $d=M/a^4$ with $\dot d=-4Hd+2(1+e-H)B$ to avoid large powers of the radius. It asserts that the remaining conformal advance stays inside the known delayed segment. In this phase the Friedmann relation is enforced by construction. The fine run tightens the tolerances, shortens integration steps and increases the early interpolation density. The replay checks coarse and fine output and saved rows to a relative tolerance of $2\times10^{-6}$ with zero absolute floor.

[A separate RK45 integration](crosscheck.py) for $m=.03$ and $g=.01$ starts at the same end of the input, uses ordinary cubic splines, separates the two densities from the beginning and switches clocks at $\ln(a/a_0)=2$. It integrates an additional copy of the Hubble rate from the acceleration law, checks it against the constraint and compares growth, temperature, curvature and both pivot estimates with the first solver. These are numerical convergence checks. Only the original $m=.08$ study gives [interval enclosures](afterturn.md).

Run the full comparison with [the main replay](README.md). To reproduce just the three new tables use the following command.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B dynamic.py

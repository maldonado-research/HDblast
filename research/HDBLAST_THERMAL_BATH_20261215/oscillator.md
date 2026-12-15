# Can a reversible oscillator reservoir supply the required force?

The [previous expansion model](../HDBLAST_SCALAR_POWER_20261214/method.md) takes a constant drag $g$ after the scalar clears the crest. The field loses power $g u^2$ and the radiation fluid gains it. Here we test a specific alternative for providing the force $-g u$, using the oscillator reservoir from the [Unified Theory research program](https://doi.org/10.5281/zenodo.25216000).

**The expansion of the shell dilutes this reservoir's response.** With the specified finite spectrum and coupling normalization below, even perfect alignment of its modes supplies less than 0.001546% of the required force at the later match. In a separate exponential response model, allowing any constant coupling and any positive relaxation parameter still gives a relative force error exceeding 95.1% somewhere in the next 20 e-folds.

These are tests on given trajectories. The motion of the shell would have to be recomputed if the force actually changed. Neither test excludes expansion with a different force.

## 1. An instantaneous energy bound

Use the [oscillator action](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/fd5622572dcace88cb20f232b1bc5754eeeccbaa/checkpoint_2026_12_13/bath/ACTION.md) in the dimensionless units of the target background. Write $c=a/4.7$ for relative radius, $u=\dot\phi$ for field speed, and $A=G'(\phi)$ for the scalar coupling. Dots denote proper time derivatives. The material number current is conserved, the internal energy has radiation pressure, and the oscillator clock uses $d\eta=dt/c$. For canonical variables $q_i,p_i$, set

$$
 Y_i=\lambda_i G(\phi)-\Omega_i q_i,\quad
 E_b=\tfrac12\sum_i(p_i^2+Y_i^2),\quad
 B=\sum_i\lambda_i^2,\quad Z=\sum_i\lambda_i Y_i .
$$

The physical density in model units is $E_b/c^4$ and the scalar force is $F=-AZ/c^4$. To replace the added fluid of density $w$ without using extra stress energy, allow the oscillators its **entire** budget, $E_b\le c^4 w$. This is generous since coherent oscillator energy need not be thermal. Cauchy–Schwarz gives

$$
 |F|^2\le \frac{2 A^2 B w}{c^4},\qquad
 A^2 B\ge \frac{g^2 u^2 c^4}{2w}\quad\text{if}\quad |F|=g|u|.
$$

The instantaneous ceiling is attainable at $p_i=0$ with $Y$ parallel to $\lambda$ and all the energy available. It applies regardless of the frequencies, phases and earlier returns. Attainability at one time says nothing about maintaining the required force.

Take $A^2=g$ as a trial normalization. This would give the target low-frequency coefficient at $c=1$ in the exponential continuum described below. For the [specific finite spectra](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/fd5622572dcace88cb20f232b1bc5754eeeccbaa/checkpoint_2026_12_14/net/SPECTRA.md) one has $B<101$. We compare that number with the required $B_{\min}=g u^2 c^4/(2w)$. This transplants the spectrum and uses the HDblast target for its coupling. The original Unified Theory calculation has its own launch and staged coupling.

| Match at log relative radius | Number of states | Required $B_{\min}$, rounded range | Maximum force as a fraction of target |
|---:|---:|---:|---:|
| 6 | 16 | $7.85$ to $8.30$ billion | 0.000114 |
| 7 | 16 | $423$ to $452$ billion | 0.00001546 |

At the later match this would require over four billion times the allowed energy at that normalization. The [replay](oscillator.py) checks the [original matches](../HDBLAST_SCALAR_POWER_20261214/match.csv) and the [modified launches](../HDBLAST_SCALAR_POWER_20261214/retimed.csv). The columns in [oscillator.csv](oscillator.csv) give $\sqrt{101/B_{\min}}$ as the force fraction cap and $B_{\min}/101$ as the minimum required energy ratio.

## 2. Can changing the coupling rescue a single exponential response?

Consider the continuum kernel $K(\eta)=\Lambda e^{-\Lambda\eta}$ for $\eta\ge0$ in the same action. Its driven response in proper time obeys

$$
 \dot Z=\Lambda(Au-Z/c),\qquad F=-AZ/c^4 .
$$

Assume constant $A$, positive constant $\Lambda$ and arbitrary initial $Z$. No bound on stored energy is needed here. This law allows an initial response in the same decaying mode. It does not describe arbitrary free motion of a continuum of oscillators. At fixed radius its low-frequency coefficient is $A^2/c^3$. The following argument avoids freezing the radius.

Start at any of the 32 match states. Let $N=\ln(c/c_{\rm match})$, and evaluate the force on the **target** flat general-relativistic continuation. Write $H=\dot c/c$ in that solution and define

$$
 y=-\frac{F}{g u},\qquad b=4H+\frac{\dot u}{u},\qquad D=\frac{\Lambda A^2}{g}.
$$

Then

$$
 \dot y=D c^{-4}-(\Lambda/c+b)y .
$$

A solution with the prescribed force has $y=1$. We first establish $b>0$ and bounds on $H,u$ along $0\le N\le20$.

### Bounds on the target history

The [background equations](../HDBLAST_SCALAR_POWER_20261214/history.py) are

$$
 H^2=z^2+u^2+2w,\quad \dot z=-mu,\quad
 \dot u=m z-(3H+g)u,\quad \dot w=g u^2-4H w .
$$

Here $z$ is the variable on the descending potential and $H$ is reset to the positive flat constraint at the match. The input tables satisfy $z_0>.144$, $H_0<.16$, $m/9<u_0<m/3$, $0<w_0<10^{-4}$ with $0<m\le.03$ and $0<g\le.30$. The subscript zero denotes this match.

While $z>.09$, the fluid stays nonnegative, $H\ge z$, and $\dot H=-3u^2-4w\le0$. At $u=m/3$ the field acceleration is negative. At $u=m/9$ it is positive since $.09>(3\cdot.16+.30)/9$. Therefore $m/9<u<m/3$ and

$$
 \frac{d z^2}{d N}=-\frac{2mzu}{H}\ge-\frac{2m^2}{3},\qquad
 z^2>.144^2-\frac{2(.03)^2}{3}\,20>.09^2.
$$

This closes the assumed bound. At $w=10^{-4}$ one has $\dot w<0$, so $z^2-2u^2-2w>0$ and the target expansion remains accelerated. Finally $b=H-g+m z/u>4(.09)-.30>0$.

### Two consecutive windows

On the proper-time intervals corresponding to $0\le N\le10$ and $10\le N\le20$, take

$$
 W_j=\int_j c^{-4}dt,\qquad U_j=\int_j c^{-1}dt,\qquad
 V_j=\int_j b\,dt=40+\ln(u_{\rm end}/u_{\rm start}).
$$

Suppose $|1-y|\le\delta$ throughout. Integration and positivity give, in each window,

$$
 (1-\delta)(\Lambda U_j+V_j)-2\delta
 \le D W_j \le (1+\delta)(\Lambda U_j+V_j)+2\delta .
$$

Use the first upper bound and second lower bound to eliminate $D$. With $R=W_2/W_1$ we obtain

$$
 \delta\ge
 \frac{V_2-RV_1+\Lambda(U_2-RU_1)}
      {V_2+2+R(V_1+2)+\Lambda(U_2+RU_1)} .
$$

The ratio is at least the smaller of its values at $\Lambda=0$ and $\Lambda\to\infty$. From $dt=dN/H$, the bounds above imply

$$
 R\le\frac{16}{9}e^{-40},\qquad
 R U_1/U_2\le(16/9)^2 e^{-30},\qquad
 38.9<V_j<41.1 .
$$

Even using $e>2$ in those two exponential bounds, both limiting ratios exceed .951. Hence **no choice of the constant coupling, relaxation rate and initial response tracks the target force to within 95.1% at all times**. This is a lower bound on the maximum relative error. It gives no bound on the integrated error or the duration of the mismatch.

The numerical checks use rational inequalities on the archived decimal states. They do not certify errors in the original numerical trajectories. A density-dependent coupling, a material with a changing number of carriers, or other driving and response terms could change the analysis. Each would require a consistent stress tensor and a fresh calculation of the perturbations.

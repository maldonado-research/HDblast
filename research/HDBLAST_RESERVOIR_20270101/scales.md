# Do the scale tests survive a change in preparation?

[Study](README.md) · [Background code](history.py) · [Fit code](calibrate.py) · [120 fits](fits.csv) · [30 boundaries](thresholds.csv)

At starting momentum $X=2$, four of 15 histories meet both benchmarks with independent inputs. None do when the kinetic pair starts with its free covariance. With $X=5$, six histories pass even with the free kinetic pair, but the mode starts above the inverse bulk length. These counts describe a chosen grid concentrated near transitions. They have no probability interpretation.

## Match both response times on the background

Retain the [earlier source, initial conditions and clocks](../HDBLAST_COUPLING_20270101/response.md). A closed shell starts at $R=2$, $H=1/2$ with two equal outgoing masses $m=8$ and zero excess wall energy. The source is a prescribed, fully aligned pulse. Its combined incident power is $l^2$. With $R=2e^N$, $H=\dot N$, $\gamma=10$, $\Gamma=.05$, $U=.039\tanh^2(\phi/.03)$, introduce forces $F,J$ initially zero. Both now have the same positive relaxation time in wall units, so the second channel also has a high-frequency roll-off.

$$
 \tau\dot F=2\sqrt\gamma\,l-\gamma v-F,\qquad
 \tau\dot J=-\Gamma v-J,\qquad
 \dot\phi=v,\qquad \dot v=F+J-3Hv-U_\phi .
$$

Assume complete local thermalization of the outgoing mechanical power and no thermal escape for this calculation,

$$
 \dot r+4Hr=(l-F/\sqrt\gamma)^2+J^2/\Gamma,\qquad
 M=\tfrac\tau2(F^2/\gamma+J^2/\Gamma).
$$

Treat $M$ as potential energy per proper volume with pressure $-M$. Adding its derivative to the field and radiation equations gives $\dot\rho+H(3v^2+4r)=l^2$ for $\rho=v^2/2+U+r+M$. The equations integrated and checked are

$$
 \dot H=R^{-2}-2m/R^4-(1+\rho)(3v^2+4r)-l^2,\qquad
 H^2+R^{-2}=\rho(2+\rho)+m/R^4.
$$

This homogeneous closure is an assumption. The [oscillator model](model.md) realizes the post-drive friction law for perturbations at frozen $H$. Deriving these two sectors and all energy exchange from one action is still open. The [escape example](heat.md) uses the previous single delayed channel, instantaneous $\Gamma$ and its previous fitted length. Its losses have not been inserted here.

## Set the two benchmarks before fitting

Let $L$ be the bulk length, $\ell=\bar M_4 L$, $H_{\rm phys}=H/L$, $M_5^3=\bar M_4^2/L$ and $\theta(r)=[180r/(\pi^2 g_\rho)]^{1/4}$. Follow the [entropy conversion](../HDBLAST_COUPLING_20270101/scales.md) at the cut $H_c=.01$, with visible $g_\rho=g_s=106.75$, $g_{s0}=43/11$, $T_0=2.72548$ K, conserved entropy thereafter, and $D_H=c_{\rm light}/(70\ {\rm km\,s^{-1}\,Mpc^{-1}})$. Treat the shell as the entire spatial section.

$$
 C=\frac{2e^{N_c}\theta(r_c)}{T_0}(g_s/g_{s0})^{1/3}
 \quad\text{in Mpc},\qquad
 K=\frac{D_H^2}{C^2\ell}\le.001,\qquad
 \chi=\frac{k_h C}{2\ell^{1/6}}\le1 .
$$

Here $C$ is a length factor, unrelated to the adjoint coefficient. The launch momentum bound assumes the high mode $k_h=.20$ per Mpc existed already at $R=2$ and had momentum at most $M_5$. Its assumed existence and its later state preparation are separate hypotheses. The minimum length is

$$
 \ell_f=\max[D_H^2/(.001 C^2),(k_h C/2)^6].
$$

Neither cutoff is a measured likelihood. For a pivot $k_*=.05$ per Mpc fix one amplitude by solving

$$
 2e^{N_*}H_*=k_* C\sqrt{\ell},\qquad
 \Theta_2=\theta(r_*)\sqrt\ell/H_*,\qquad
 S_{\rm req}=\frac{(2.1\times10^{-9})24\pi^2 v_*^2\ell^2}{H_*^4}
 = S(H_*,\tau,X,\Theta_2,\alpha).
$$

Use the crossing equation to eliminate $\ell$ and search after the field turns and the pulse ends, up to $N=19$. The massless field is a proxy for the source of curvature fluctuations. The conversion from this variance to power is inherited, without solving metric or radiation perturbations. A change in $S$ shifts the crossing itself.

## Compare like with like

At $\tau=.00343$ the longest connected accelerated interval spans 62.65555 e-folds. The conversion gives $C=107.1243$ Mpc, $\ell_f=1.59834$ million. Each row below refits the pivot. The least-cost choice in this table uses one common fraction $\alpha$ at all frequencies, optimized at each trial pivot.

| $X$ | Preparation | $\ell$ in millions | $10^3 K$ | $\chi$ | Both |
|---:|---|---:|---:|---:|---|
| 2 | Independent | 3.068 | .521 | .889 | Yes |
| 2 | Least common cost | 3.048 | .524 | .890 | Yes |
| 2 | Half shift | 1.786 | .895 | .973 | Yes |
| 2 | Free initial velocity | 1.272 | 1.256 | 1.029 | No |
| 5 | Independent | 5.856 | .273 | .798 | Yes |
| 5 | Least common cost | 5.752 | .278 | .800 | Yes |
| 5 | Half shift | 3.943 | .405 | .852 | Yes |
| 5 | Free initial velocity | 4.072 | .392 | .848 | Yes |

For $X=2$ the fitted starting momentum times $L$ is about .564. For $X=5$ it is 1.410. Both cases can have $TL\gg1$, so one needs a microscopic justification of a four-dimensional effective treatment. Results are sensitive to the preparation rule.

Alternatively put $\ell=\ell_f$ **before** computing the pivot. At $X=2$ one needs $S_*=1.25917446$ and obtains

$$
 S(\alpha)=4.65530637-8.48031117\alpha+4.62486610\alpha^2.
$$

The unique solution in $[0,1]$ is $\alpha=.59088251$. The floor signal is sufficient for smaller fractions. A positive excess at the floor and a deficit at the high end ensure a crossing between them. A deficit at the floor alone cannot exclude additional crossings. See the [branch checks](band.md) and [arbitrary-frequency result](bound.md). The fixed $H=.282,\Theta_2=72$ example in the interactive article illustrates the same mechanism at another temperature.

The fit code checks the gravitational constraint at accepted solver steps and compares three histories and their fits using Radau and a doubled spectral quadrature order against the LSODA sample. The CSV fields for work and determinant refer to the initial kinetic pair and the energy convention in [model.md](model.md). The vacuum column is the cold channel alone. The warm column includes its zero-point term.

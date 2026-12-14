# Can thermal diffusion supply the fitted drag?

The perturbation calculation specifies a constant dissipation rate and assumes short-lived thermal noise. Can the earlier [gauge-heating candidate](https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_GAUGE_HEATING_20261212/field_range.md) explain that input? Consider just one microscopic law $\Upsilon=\kappa_{\rm d} T^3/f^2$ with fixed coefficient and scale $f$. It is motivated by thermal diffusion of topological charge in linear response. Test the original illustrative coefficient $\kappa_{\rm d}=10^{-5}$, now with $g_\rho=106.75$.

## A test independent of the fitted coupling scale

Write $D=\pi^2 g_\rho/30$, $X=T/H_{\rm phys}$ and let $\epsilon=|\dot\Phi|/(fT)$ measure the bias per transition. The dot here denotes **physical** proper time. With $\rho_r=DT^4$ and $\dot\rho_r+4H_{\rm phys}\rho_r=\Upsilon\dot\Phi^2$ one obtains

$$
 \epsilon^2=\frac{D}{\kappa_{\rm d}X}
 \left(4+\frac{d\ln w}{d\ln a}\right),\qquad
 \frac{f}{T}=\sqrt{\frac{\kappa_{\rm d} X}{3Q}},\qquad
 Q=\frac{\Upsilon}{3H_{\rm phys}} .
$$

These identities follow by substitution and require no slow-roll expansion. They test the values at one time. The [calculation](drag.py) obtains $f$ directly from the fitted drag $g=L\Upsilon$, evaluates the bias from the field velocity and checks the first identity independently.

For input 0 at the later match the eight primary fits have $X$ between 11.5 and 119.4. At the pivot they would require $\epsilon$ between **342 and 1,106**, far outside the illustrative weak-bias range $\epsilon\le.1$. Fitting $f$ cannot reduce those values while retaining the same drag. In the earlier 10 nm example the inferred bias is about .00269, but a fixed $f$ tuned to $g=.01$ at the pivot would imply $g\simeq.000170$ at our late radiation cut. See [all ten tests](drag.csv). The cut differs from the previous study's time.

These checks rule out interpreting the assumed constant as that specific weak-bias law along these backgrounds. A temperature-dependent model must be integrated anew. For example, with constant thermal degrees $\delta g/g=3\delta w/(4w)$ changes the perturbation system itself. A [recent analysis of Standard Model warm inflation](https://arxiv.org/abs/2611.31600) examines how large biases and chemical potentials complicate the microphysics. Our illustrative coefficients do not constitute a Standard Model calculation.

## A separate check on instantaneous response

The [earlier finite-response model](https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_HEAT_RESPONSE_20261212/material.md) draws on the [material response study](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7377d2ee166741770a973c25098d5c14d5720b13/checkpoint_2026_12_12/compression/RESPONSE.md). For a single storage variable $y$ with $\dot y=\sqrt{g\lambda}u-(\lambda+2H)y$ in model units, the heating rate is $\lambda y^2$. At fixed $H,u$ its steady value divided by $gu^2$ is $[\lambda/(\lambda+2H)]^2$. Setting the trial relaxation rate to $\lambda=TL$ gives $[X/(X+2)]^2$. The eight fits give 0.726–0.968. Achieving 1% agreement in this example would require $\lambda/H>396.99$. This is a check on one additional model. It provides neither a universal minimum relaxation time nor a new noise prescription.

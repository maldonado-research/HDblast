# A change in tilt without a change in pivot power

**A choice about when fluctuations begin can move the spectral index by more than the quoted CMB uncertainty.** We can isolate this effect without changing the fitted length, the homogeneous cosmology or even the initial state of the pivot mode. We change only the rule used for neighboring spatial wavelengths. This section reports an exploratory follow-up to the [eight primary examples](README.md).

## An exact local identity

Write $\mathcal P(k,x_i)$ for the final curvature power when a spatial mode of comoving wavenumber $k$ starts at $x_i=\kappa_i/H_i$, with $\kappa=kR_0/a$ as in the [method](method.md). Keep the state prescription fixed (minimal or thermal). The pivot always starts at $x_i=5$. Let

$$
 S=\left.\frac{\partial\ln\mathcal P}{\partial\ln x_i}\right|_{k_*},
 \qquad \epsilon_i=-\frac{d\ln H}{d\ln a}\bigg|_i,
 \qquad \alpha_i=\frac{d\ln T}{d\ln a}\bigg|_i .
$$

The partial derivative includes the change in starting covariance and the change in duration of the noise integral. By the chain rule the index for any differentiable choice of starting slice is

$$
 n_s=n_s^{(x)}+S\frac{d\ln x_i}{d\ln k},\qquad
 \frac{d\ln x_i}{d\ln k}=1-(1-\epsilon_i)\frac{d\ln a_i}{d\ln k}.
$$

For a rule $\kappa_i\propto F(a_i)$ we have $d\ln a_i/d\ln k=1/(1+d\ln F/d\ln a_i)$ when this denominator is nonzero. This gives four useful checks.

| What stays fixed across neighboring modes | Coefficient multiplying $S$ |
|---|---:|
| Ratio to the Hubble rate $x_i$ | $0$ |
| Physical momentum $\kappa_i/L$ | $\epsilon_i$ |
| Ratio of physical momentum to temperature | $(\epsilon_i+\alpha_i)/(1+\alpha_i)$ |
| A single starting time for all modes | $1$ |

The [calculation](surfaces.py) uses $\epsilon_i=3(u^2+4w/3)/H^2$ and $\alpha_i=gu^2/(4Hw)-1$. It finds each starting time on the background and solves the stochastic transfer again. With symmetric steps of .001 in log wavenumber and log starting ratio, the direct indices and the chain rule agree to within $3\times10^{-7}$. The two gauges agree on the derivatives to within $10^{-7}$. A second calculation at log step .1 checks how well the local slope describes a wider interval. The common-time examples in particular can have appreciable scale dependence. This local comparison makes no assumption of a pure power law over the full CMB band.

## Results with the same pivot

| Drag | State | Fixed $x_i$ | Fixed momentum | Fixed momentum / temperature | Common time |
|---:|---|---:|---:|---:|---:|
| .01 | Minimal | .97674 | .97826 | .97861 | 1.15052 |
| .01 | Thermal | .97707 | .97296 | .97201 | .50839 |
| .03 | Minimal | .98190 | .98250 | .98262 | 1.04648 |
| .03 | Thermal | .97888 | .97608 | .97551 | .67558 |
| .10 | Minimal | .98214 | .98219 | .98220 | .98714 |
| .10 | Thermal | .98041 | .97890 | .97872 | .84087 |
| .30 | Minimal | .97932 | .98862 | .98803 | 1.64217 |
| .30 | Thermal | .98161 | .98208 | .98205 | 1.01547 |

Each threshold is chosen **within a row** to agree at the pivot. Comparing the columns tests the effect of the rule alone. In the thermal case with $g=.01$, the momentum and temperature rules move the tilt toward the [CMB plus DESI reference](https://arxiv.org/abs/2512.10613) of $.9728\pm.0029$. In the minimal case with $g=.30$ they move it farther away. Selecting the most favorable column after this exploration would not constitute evidence for that prescription.

## Does a launch work at lower drag?

The [six examples](joint.md) use $g=.10$ and .30 with minimal starting fluctuations. We added a separate comparison for two weaker drag values because the thermal states there gave smaller tilts. We chose stretches near or above the 90% bandwidth target for those fitted lengths. We report both inputs at **all twelve** points in this comparison. Neither grid is a random sample.

The [launch table](launch.csv) stops at the first of $n=\ln(a/a_{\rm contact})=7$ or $n=-.5$. The latter is a numerical stopping rule during contraction. No conclusion about the future beyond it follows. We track sign changes of $H$ and check the exit, rate and elapsed time at two numerical resolutions.

| Drag | Stretch | Input 0 | Input 1 |
|---:|---:|---|---|
| .01 | 9, 10, 12 | Contracts in all three | Contracts in all three |
| .03 | 6 | Expands to match | Expands to match |
| .03 | 7 | Bounces, then contracts | Expands to match |
| .03 | 8 | Contracts | Contracts |

At $g=.03$, stretch 7, the inputs select **different outcomes** under the same response. Yet all three expanding cases at this drag produce almost the same local spectra. Calibrating with thermal fluctuations gives $L\simeq1.029\times10^{-30}$ m, $r_{\rm vac}\simeq.00769$ and the same indices as the fourth row above to the precision shown. The portions of the pulse energy below the trial scale are 85.50%, 88.12% and 91.53% in order of increasing stretch and then input. Only input 1 at stretch 7 reaches 90% here. The launch can be sensitive to the source even as the final local tilt loses that information.

## Can the assumed thermal state be prepared?

For a separate test, keep the lengths fitted above and **change the pivot state itself**. Start with minimal fluctuations at $\kappa=1$, when physical momentum equals the inverse bulk length. Evolve the same equations with thermal exchange through to the usual readout at $x=.001$. There is no reset at $x=5$. The [last three rows](surfaces.csv) at $g=.03$ give only **65.3%** of the target power. For the original thermal fit at $g=.01$ the fraction is **41.5%**. The dimensionless integrated drag $g(t_i-t_{\rm entry})$ between $\kappa=1$ and $x_i=5$ is about .144 and .041 respectively. Drag alone need not describe the rate of equilibration.

The inverse bulk length is a trial boundary of the four-dimensional approximation. It differs from the higher scale $M_5$ used to assess the incident pulse. These tests do not rule out a previously populated state. They specify what an explanation of that state needs to achieve. A microscopic prescription should determine both the covariance and the time when each mode acquires it, before using the tilt to judge the model.

# How large is the hot sphere, and where was the pivot at launch?

[Main study](README.md) · [Trajectory](model.md) · [Numerical results](ruler.csv) · [Replay](ruler.py)

At $A=.552$ the same trajectory can meet a size benchmark and reproduce one reference amplitude **if we choose the bulk length using a cold scalar estimate**. At that length the pivot's physical momentum at launch is $2.401$ times a trial bulk Planck scale. Requiring a lower momentum from launch onward puts the cold power below $5.83\times10^{-14}$ throughout the allowed part of the first accelerating interval. Preparing the mode later would change the question.

These statements are conditional on the geometry, thermal history and perturbation prescription below. The calculation uses [one numerical history](path.csv). The [comparison](scan.md) shows how other launches change the result.

## The entropy constraint

Use $R=2e^N$ for dimensionless radius, $R L$ for physical radius and $H_{\rm phys}=H/L$ in natural units. At $B=1$, matching low-density gravity in $H^2+R^{-2}=2\rho+\rho^2+m/R^4$ sets the density unit to $6\bar M_4^2/L^2$. Define $\ell=\bar M_4 L$ and $\theta(r)=[180r/(\pi^2 g_\rho)]^{1/4}$. Assume that the fluid $r$ is thermal visible radiation at the [cut](events.csv) $t_c=500$, with $N_c=67.881916$ and $r_c=1.00687\times10^{-6}$. Use $g_s=g_\rho=106.75$. The bath holds over 99.9999% of the wall energy. Its temperature depends on the chosen time.

Identify the sphere with a complete closed Friedmann section and conserve comoving entropy after the cut. Equating the two values of $2\pi^2 R_{\rm phys}^3(2\pi^2 g_s T^3/45)$ gives the present physical radius $\mathcal R_0$ and the implied curvature magnitude $K$,

$$
T_c=\theta(r_c)\bar M_4/\sqrt{\ell},\qquad
\mathcal R_0=R_c L\frac{T_c}{T_0}
 \left(\frac{g_s}{g_{s0}}\right)^{1/3}=C\sqrt{\ell},
\qquad
K=-\Omega_{K0}=\left(\frac{c}{H_0\mathcal R_0}\right)^2 .
$$

Here $C=1010.30034$ Mpc. We use the [earlier thermal conventions](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_SHELL_SPECTRUM_20261214/cosmology.md), with $\bar M_4=2.435\times10^{18}$ GeV, $T_0=2.72548$ K, $g_{s0}=43/11$ and $H_0=70$ km/s/Mpc. [The code](ruler.py) gives all conversions. The column `K` in [ruler.csv](ruler.csv) refers to today. The background tables give $(RH)^{-2}$ at their own times.

For this history $K L=1.45624\times10^{-33}$ m. An illustrative $K\le .01$ thus requires $L\ge1.45624\times10^{-31}$ m. For $K\le .001$ multiply this lower limit by ten. If subsequent comoving entropy increases by a factor $\Delta$, $C$ scales as $\Delta^{1/3}$ and the lower limit as $\Delta^{-2/3}$. The calculation assumes $\Delta=1$. It leaves thermalization, the later matter density and late acceleration to a completion of the model.

How much entropy could the remaining field add? In the [fixed-fluid continuation](tail.md) the scalar energy $S$ obeys $S/r\le1.01\times10^{-7}\exp[-.033(t-t_c)]$. Thus $d\ln(rR^4)/dt=\Gamma v^2/r\le2\Gamma S/r$. If thermal equilibrium and constant degrees hold, the bath entropy scales as $(rR^4)^{3/4}$. Its logarithmic increase from this source is below $3\Gamma(1.01\times10^{-7})/(2\times .033)<2.30\times10^{-7}$ over the interval covered by that bound. New sources or a change in the evolution equations require a separate analysis.

## Calibrating one wavenumber

Here $k$ denotes a wavenumber measured today and $p$ denotes physical momentum. Approximate the large integer harmonics by a continuum with $q=k\mathcal R_0$ in place of $\sqrt{n^2-1}$. For $k_*=.05$ per Mpc locate $R_* H_*=q_*$ on the descent. The field normalization $\Phi=\sqrt6\bar M_4\phi$ follows by matching the kinetic density. Take a free field fluctuation $H_{\rm phys}/(2\pi)$, a time shift $\delta\Phi/\dot\Phi$ and the leading four-dimensional vacuum tensor estimate. With $v=d\phi/dt$ in model time this gives

$$
A_{\rm cold}=\frac{H_*^4}{24\pi^2 v_*^2\ell^2},\qquad
P_{t,\rm vac}=\frac{2H_*^2}{\pi^2\ell^2},\qquad
r_{\rm vac}=\frac{P_{t,\rm vac}}{A_{\rm cold}} .
$$

Changing $L$ also moves the crossing. Eliminating $\ell$ first gives a useful calibration equation on the trajectory,

$$
R_*^2 |v_*|=\frac{(k_* C)^2}{\sqrt{24\pi^2 A_{\rm ref}}},\qquad
\ell=\left(\frac{R_*H_*}{k_* C}\right)^2 .
$$

Use $A_{\rm ref}=2.1\times10^{-9}$ as a [Planck-based input](https://arxiv.org/abs/1807.06209). At the fitted length $q_*=58{,}817.57$, $H_*=.458239$ and $v_*=-.000219607$. The pivot exits 53.528 e-folds before acceleration first ends. $N_*$ in the table counts forward from launch.

| Choice of $L$ | $L$ in m | $T_c$ in GeV | $K$ | $N_*$ | $A_{\rm cold}$ | $p_{*,i}/M_5$ |
|---|---:|---:|---:|---:|---:|---:|
| Size boundary | $1.456\times10^{-31}$ | $1.170\times10^{15}$ | .01 | 7.756 | $1.351\times10^{-3}$ | 7.244 |
| Cold calibration | $1.099\times10^{-28}$ | $4.259\times10^{13}$ | $1.325\times10^{-5}$ | 11.069 | $2.100\times10^{-9}$ | 2.401 |
| Pivot at $M_5$ at launch | $2.104\times10^{-26}$ | $3.078\times10^{12}$ | $6.922\times10^{-8}$ | 13.697 | $5.167\times10^{-14}$ | 1 |
| Earlier length benchmark | $10^{-8}$ | 4,464 | $1.456\times10^{-25}$ | 34.048 | $8.033\times10^{-50}$ | .001132 |

## What follows from a momentum limit at launch?

Adopt the [trial normalization](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_SCALAR_POWER_20261214/inventory.md) $M_5^3=\bar M_4^2/L$. A comoving mode present since $R_i=2$ has its highest physical momentum there. Thus

$$
\chi(k)=\frac{p_i(k)}{M_5}
=\frac{k C}{2\ell^{1/6}},\qquad
K\chi(k)^2=\left(\frac{k c}{2H_0\ell^{2/3}}\right)^2.
$$

The second identity removes the thermal history at fixed $\ell$. A smaller $K$ demands a higher launch momentum at the same observed $k$. If every mode up to $k_{\max}$ must respect $\chi\le1$, the largest accessible $k_{\max}$ is $2H_0\sqrt K\,\ell^{2/3}/c$. The [neighboring launches](scan.csv) test how this changes as the initial impulse and potential width vary.

For the trajectory here, $\chi(k_*)\le1$ requires $\ell\ge(k_* C/2)^6=2.59623\times10^8$. The following argument bounds the cold power for **all** such lengths with a crossing during the first accelerating interval.

1. $\mathcal E=H^2+R^{-2}$ starts at $.5$ and never increases on the expanding trajectory. The drive does nonnegative work and $\dot{\mathcal E}=-2H[(1+\rho)(3v^2+4r)+2m/R^4+jv]$. Through $N=13$ we have $RH\le2e^{13}\sqrt{.5}<6.26\times10^5$, below the minimum $q_*=8.139\times10^5$ from the momentum limit.
2. At $N=13$ the numerical inputs are $\mathcal E=.20998208$, $\phi=.26995986$ and $v=-.00022799$. Hence $H<.46$ from there to exit. The field stays positive during acceleration since at $\phi=0$ the acceleration would be negative. A negative $v$ cannot cross upward through zero when $U_{\phi}>0$. The [exit field](events.csv) is $.050546$, so $.04<\phi<.270$. Across this interval $U_{\phi}=4\tanh(\phi/.05)\,[1-\tanh^2(\phi/.05)]>3.26\times10^{-4}$.
3. For $w=-v$ we have $\dot w=U_{\phi}-(3H+.05)w>0$ on the boundary $w=.00022$. The field therefore keeps $w>.00022$. Substitution gives

$$
A_{\rm cold}<\frac{.46^4}{24\pi^2 (.00022)^2 (2.59\times10^8)^2}<5.83\times10^{-14}.
$$

This bound uses numerical premises and the stated cold prescription. The cutoff itself is a trial condition. At the cold calibration the pivot falls below $M_5$ after $N=\ln 2.401\simeq.876$. Later preparation is possible in principle. Requiring $pL<1$ for a four-dimensional treatment leaves only $-\ln H_*=.780$ e-folds before pivot crossing.

**The temporal bandwidth of the drive tests a different issue.** Extend the force $j=30As^2(1-s)^2/\delta$ for $s=t/\delta$ by zero beyond its support. Both $j$ and its first derivative vanish at the edges. Direct integration gives $\int j^2 dt=10A^2/(7\delta)$ and $\int (j'')^2dt=720A^2/\delta^5$. By Parseval, the fraction of the squared Fourier norm of $j$ above $|\omega|=M_5 L$ is at most $504/(\delta M_5 L)^4$, or $3.59\times10^{-9}$ at the cold calibration. This describes only the imposed force. The energy transfer uses $jv$, and the spatial state of the perturbations remains unspecified.

## How fragile are the cold estimates?

At the cold calibration the slopes at fixed $L$ are $n_{s,\rm cold}=.96189$ and $n_{t,\rm vac}=-1.570\times10^{-6}$, with $r_{\rm vac}=1.102\times10^{-5}$. For $\epsilon=-\dot H/H^2$ and $\eta_v=\dot v/(Hv)$ the derivatives of the two test spectra obey

$$
n_{s,\rm cold}-1=\frac{-4\epsilon-2\eta_v}{1-\epsilon},
\qquad n_{t,\rm vac}=\frac{-2\epsilon}{1-\epsilon}.
$$

Here $-8 n_{t,\rm vac}/r_{\rm vac}=1.139$. The background includes the quadratic density term, which contributes $\rho/2\simeq.05$ relative to the linear term. The radiation fraction is just $1.30\times10^{-8}$, yet its enthalpy relative to the scalar is $4r/(3v^2)=.0360$. Both contributions enter $\dot H$.

For a sensitivity test freeze $H$, $\Gamma$ and the putative bath temperature at crossing. Take a massless spectator on de Sitter space with a local thermal force $\xi$. In physical time $\tau$ the test mode obeys

$$
\partial_\tau^2\delta\Phi+(3H_{\rm phys}+\Gamma/L)\partial_\tau\delta\Phi+p^2\delta\Phi=\xi,
\qquad p\propto e^{-H_{\rm phys}\tau}.
$$

Assume white noise of strength $2(\Gamma/L)T$ multiplying delta functions in physical time and proper volume. This test neglects metric, fluid and bulk response, as well as the actual potential curvature $U_{\phi\phi}/H_*^2\simeq-.060$ at $\phi_*=.27090$. For $x=p/H_{\rm phys}$ and $\nu=(3+\Gamma/H)/2$, the [late response to a velocity impulse](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_SCALAR_POWER_20261214/method.md) is $2^{\nu-1}\Gamma_{\rm E}(\nu)x^{-\nu}J_\nu(x)/H_{\rm phys}$, where $\Gamma_{\rm E}$ is Euler's gamma function. Integrating the independent kicks from $x=X$ down to zero gives the following variance relative to the cold field variance per log interval,

$$
\frac{P_{\delta\Phi,\rm kicks}}{(H_{\rm phys}/2\pi)^2}
=4\frac{\Gamma}{H}\frac{T}{H_{\rm phys}}
\int_0^X x^2[2^{\nu-1}\Gamma_{\rm E}(\nu)x^{-\nu}J_\nu(x)]^2dx .
$$

If the radiation was already thermal, then $T/H_{\rm phys}=9.82$ at the cold calibration. The ratios are **0.742 for $X=2$ and 1.714 for $X=5$**. The latter starts at $pL=2.29$, beyond the inverse bulk length. Even the former starts at $pL=.916$. In the size-boundary row $T/H_{\rm phys}<1$, so the classical thermal test has especially weak justification. These ratios illustrate sensitivity to assumed noise and preparation. Inferring a curvature spectrum would require the coupled perturbations, their state, the microscopic exchange law and bulk boundary conditions. No observational likelihood has been evaluated.

## Replay

Run `python3 -IB ruler.py` beside [path.csv](path.csv) and [events.csv](events.csv). Add `--write` to replace [ruler.csv](ruler.csv). The code uses six neighboring samples for interpolation, brackets the pivot on the descending branch and differentiates the log spectra with a five-point stencil at spacing .02 in $\ln k$. It checks the local slope identities, the launch bound inputs and the zero-drag Bessel kernel. A comparison run halves the sampling density, doubles the slope spacing and reduces Simpson quadrature from 512 to 256 panels. This changes each output by less than two parts per million. This checks the post-processing of the recorded trajectory. The [independent background replay](audit.md) covers the numerical evolution.

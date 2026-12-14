# From the shell to a curvature spectrum

**What is being calculated?** The [previous study](../HDBLAST_SHELL_SPECTRUM_20261214/dynamic.md) used a cold single-field estimate on a dissipative background. Here we propagate fluctuations of the scalar and radiation together with the gravitational constraints in a four-dimensional comparison model. Thermal kicks transfer energy between the two components. We solve the linear response in two gauges. The incident pulse still sets homogeneous initial conditions. The calculation does not derive spatial fluctuations of that pulse or the full five-dimensional perturbation problem.

## 1. Match once, then evolve the background and perturbations consistently

Use $c=\hbar=k_B=1$. The length $L$ sets the unit of proper time, the dimensionless radius is $a$ and $H=\dot a/a$. Write $\ell=\bar M_4 L$, with reduced Planck mass $\bar M_4=2.435\times10^{18}$ GeV. To convert a length in metres use $\hbar c=1.973269804\times10^{-16}$ GeV m. The canonical field is $\Phi=\sqrt 6\,\bar M_4\phi$ and densities are in units $6\bar M_4^2/L^2$. The scalar speed is $u=\dot\phi$. The added fluid has density $w$ and pressure $w/3$.

[The shell integration](match.py) uses both archived 16,384 inputs, reflection amplitude $-.3$, the full delayed channel and the same smooth activation of the additional drag. We evolve through the first minimum to $n=\ln(a/a_{\rm contact})=6$ and 7. The [matching rows](match.csv) track the channel and the additional fluid separately. The original calculation uses $m=.03,g=.01$. We also test $m=.02$ at $g=.01,.03,.1,.3$. The scalar is past the join, and the new drag has reached $g$ on each matching slice.

Start a separate expanding flat GR solution from the same $a,\phi,u,w$. We discard spatial curvature, the quadratic density correction, the bulk term and the channel and port forces. We reset $H$ to the positive GR constraint. This changes $H$ by about 0.26%–0.31% on these slices. It is a change of effective equations, with no claim of exact junction matching. Directly inserting the original shell expansion rate into the flat GR perturbation equations would violate the background identities. Varying the matching slice probes only part of the uncertainty.

With $P_0=.01272$, $D=.0012$ and join width $W=.00003$, write $z=\sqrt{2P_0}-m(\phi-D-W/2)$ so that $V=z^2/2$. The joint changes studied [separately](joint.md) rescale $D$. The GR background satisfies

$$
 H^2=z^2+u^2+2w,\quad \dot H=-3h,\quad h=u^2+4w/3,
$$

$$
 \dot z=-mu,\qquad \dot u=mz-(3H+g)u,\qquad \dot w=gu^2-4Hw .
$$

Define the end by downward passage through $\ddot a=0$. Continue for $40\max(1/g,g/m^2)$ more time units, covering both weak and overdamped decay scales. Check that the fluid fraction exceeds .999999 and the change in $\ln(a^4 w)$ in the last tenth of the continuation is below $10^{-6}$. The late temperature is conditional on equilibrium and depends on the chosen cut.

## 2. Radius and pivot must move together

Use $g_\rho=g_s=106.75$ and define $\theta(w)=(180w/(\pi^2g_\rho))^{1/4}$. The equilibrium temperature obeys $TL=\theta(w)\sqrt\ell$. Conserving comoving entropy from the cut to today in the same whole closed volume gives

$$
 R_0=a_{\rm cut} L\,\frac{T_{\rm cut}}{T_0}
      \left(\frac{g_s}{g_{s0}}\right)^{1/3},\qquad
 K=|\Omega_{K0}|=\left(\frac{c}{H_0 R_0}\right)^2 .
$$

Use $T_0=2.72548$ K, $g_{s0}=43/11$ and $H_0=70$ km/s/Mpc as in the [earlier comparison](../HDBLAST_SHELL_SPECTRUM_20261214/cosmology.md). This gives an implied curvature, conditional on the subsequent history. It does not reproduce the present matter and dark-energy densities. We approximate large spherical degrees by a continuum with dimensionless physical wavenumber $\kappa=k R_0/a$ at comoving $k$ measured today, and $x=\kappa/H$.

At fixed dimensionless background $R_0\propto \sqrt L$ and $K\propto 1/L$. **Every trial length changes which spatial degree represents the pivot.** [The solver](history.py) locates the new times for initialization at $x_i$, crossing at $x=1$ and readout at $x_f=.001$. All are on the accelerating branch. The main examples use $x_i=5$. At $K=.01$ in the original comparison, we use $x_i=2$ because a start at 5 would precede the later match. That is a particularly short baseline for a vacuum prescription.

## 3. Energy transfer and constraints

Choose spatially flat gauge with lapse perturbation $A$, normal expansion perturbation $S$ and no anisotropic stress. The state $X=(F,P,D_r,Q_r)^T$ contains the scalar fluctuation, its normal velocity $P=\delta\dot\phi-uA$, the fluid density perturbation and the potential $\delta T^0{}_{i,r}=\partial_i Q_r$. For total density and momentum perturbations $E,q$,

$$
 E=uP-mzF+D_r,\qquad q=Q_r-uF,\qquad A=-3q/H,\qquad S=3E/H .
$$

Take a constant local friction in the fluid frame. In model units the exchange covector into radiation is $-(g U_r^\mu\partial_\mu\phi-\xi)\partial_\nu\phi$. Use the following system, equivalent under the stated transformation to the [forward Newtonian equations](newton.md).

$$
\begin{aligned}
 \dot F &= P+uA,\\
 \dot P &= \dot u A-(3H+g)P-(\kappa^2+m^2)F-uS+\xi,\\
 \dot D_r &= \dot w A-4HD_r-\tfrac43 wS+\kappa^2 Q_r+2guP-u\xi,\\
 \dot Q_r &= -3HQ_r-D_r/3-\tfrac43wA-guF .
\end{aligned}
$$

The same random process enters twice, with opposite energy transfer. With $b=(0,1,-u,0)^T$, neither $E$ nor $q$ changes directly in the impulse. Independent kicks would violate that cancellation. This is the correlation emphasized in [DSWIM, section 4.2](https://arxiv.org/html/2606.23518#S4.SS2). Its quantum-noise prescription differs from our finite initial field state.

The output is $\mathcal R=-Hq/h$. As internal checks, the comoving density perturbation obeys

$$
 \frac{d}{dt}(E-3Hq)=-(3H+3h/H)(E-3Hq)+\kappa^2q,
$$

and $X=(u,\dot u,\dot w,-4w/3)^T/H$ solves the homogeneous zero-gradient equation with $\mathcal R=1$. [The tests](flat.py) check the momentum and density relations and the adiabatic solution.

## 4. Normalize the fluctuations

Assume local classical noise for the canonical scalar with strength $2\Upsilon T$, $\Upsilon=g/L$, per proper volume and physical time. Converting to the dimensionless field, Fourier transforming and multiplying the covariance by $(kR_0)^3/(2\pi^2)$ gives a diffusion term per log wavenumber

$$
 \mathcal D(t)bb^T,\qquad
 \mathcal D(t)=\frac{g\,\theta(w)\kappa^3}{6\pi^2\ell^{3/2}} .
$$

The $a^{-3}$ from proper volume is included in $\kappa^3$. This assumes equilibrium during the noise interval, a correlation time and length short on the relevant scales, and a perfect fluid without additional viscous or charge noise. [Recent work on environmental backreaction](https://arxiv.org/abs/2611.35959) shows why additional fluid modes can matter. A large $T/H_{\rm phys}$ alone does not establish equilibration or Markovian behavior.

**Minimal initialization.** The finite-time field variance per log interval is $\kappa_i^2/(24\pi^2\ell^2)$. Use a complex mode with $P=(-H_i-i\kappa_i)F$ for the real symmetrized covariance. The fluid perturbations initially vanish. This leading positive-frequency choice does not give the exact quantum state of an interacting system. Thermal exchange starts at the initial slice.

**Thermal initialization.** Multiply that field covariance by $1+2n_B$ with $n_B=1/[\exp(\kappa_i/(T_i L))-1]$. Add independent ideal equilibrium fluid fluctuations. The local energy and longitudinal momentum susceptibilities in physical units are $4\rho_r T$ and $(\rho_r+p_r)T$, from thermal energy variance and linear momentum response. For the density and momentum *potential* this gives initial spectral variances

$$
 \mathcal P_{D_r}=\frac{w_i\theta_i\kappa_i^3}{3\pi^2\ell^{3/2}},\qquad
 \mathcal P_{Q_r}=\frac{w_i\theta_i\kappa_i}{9\pi^2\ell^{3/2}} .
$$

Both prescriptions receive identical subsequent exchange noise. These are contrasting initial conditions. They do not bracket all possible states. There is no added independent quantum white noise. A finite-temperature open quantum treatment could change the answer, especially for weak coupling, finite start times or nonlocal dissipation.

## 5. Backward response and checks

Write the deterministic equations as $\dot X=M X$ and the final readout as $c^T X_f$. Evolve the dual vector backwards with $\dot y=-M^T y$, $y(t_f)=c$. For initial covariance $C_i$ per log wavenumber,

$$
 \mathcal P_{\mathcal R}=y_i^T C_i y_i+
 \int_{t_i}^{t_f}\mathcal D(t)\,[y_P(t)-u(t)y_D(t)]^2\,dt .
$$

This follows by differentiating $y^T X$ and using the white-noise covariance. It retains the cross term and integrates the variance of one output without Monte Carlo sampling. [power.py](power.py) separates the driven, finite-time vacuum, extra Bose and initial fluid terms. At fixed dimensionless mode, the first and last scale as $\ell^{-3/2}$ and the vacuum term as $\ell^{-2}$. The Bose factor varies with $\ell$. At fixed observed $k$, the pivot shift in section 2 also applies.

[The independent solver](newton.py) evolves covariance matrices **forward** in Newtonian gauge. For five separate checks we require relative differences below $10^{-8}$ against the tighter flat calculation for every one of the four components. The [gauge table](gauge.csv) also compares minimal power at $x_f=.001$ with the late radiation cut. Both initializations agree between the two readout times to within three parts per million for those checks. This tests the numerical methods under a common physical prescription.

For a further check remove gravitational backreaction and mass from a test scalar on fixed de Sitter space with constant $g,H,T$. The Bessel equation in $x=\kappa/H$ has order $\nu=(3+g/H)/2$. The constant mode response is proportional to $2^{\nu-1}\Gamma(\nu)x^{-\nu}J_\nu(x)$. After dividing the frozen field power by $g\theta/(6\pi^2\ell^{3/2})$ the noise integral is

$$
 I(X)=\int_0^X x^2[2^{\nu-1}\Gamma(\nu)x^{-\nu}J_\nu(x)]^2 dx,\quad
 I(\infty)=\frac{\Gamma(\nu)^2\Gamma(2\nu-2)\Gamma(3/2)}
 {\Gamma(\nu-1/2)^2\Gamma(2\nu-1/2)} .
$$

The infinite integral follows from the [Weber–Schafheitlin integral](https://dlmf.nist.gov/10.22#E57). In the zero-drag limit the normalized integral is $\pi/6$. [Nine finite comparisons](benchmark.csv) use independent Bessel quadrature and a two-state covariance evolved to $x=10^{-6}$. The zero-drag comparison uses a unit source after dividing out the normalization.

## 6. What is fitted

At $k_*=.05$ per Mpc solve for $\ln L$ in $10^{-31}$ to $10^{-25}$ m to set $A_s=2.1\times10^{-9}$ in the shallower examples. This is a [Planck-based reference](https://arxiv.org/html/1807.06209). We report a root and make no global uniqueness claim. Then hold $L$ fixed and compute

$$
 n_s=1+\frac{\ln[\mathcal P_{\mathcal R}(k_* e^\Delta)/\mathcal P_{\mathcal R}(k_* e^{-\Delta})]}{2\Delta},\qquad
 r_{\rm vac}=\frac{2H_*^2}{\pi^2\ell^2 A_s} .
$$

Use $\Delta=.1$. Halving it with tighter solver tolerances changes the reported index by less than $2\times10^{-6}$ in the eight primary fits. The tensor numerator is the leading four-dimensional vacuum estimate. It excludes sourced tensors, thermal contributions, and bulk excitations. We have no CMB likelihood or fit to the observed late cosmology.

**Comparison scales.** [A joint CMB analysis](https://arxiv.org/abs/2512.10613) quotes $n_s=.9682\pm.0032$ for CMB alone, $.9728\pm.0029$ with DESI BAO, and $r<.034$ at 95% confidence for the same pivot under an assumed tensor consistency relation. Some model values are in tension, especially with the CMB-only tilt. The fitted lengths, drag, state and initialization time change that comparison. [A December 2026 paper](https://arxiv.org/html/2612.16093v1) reports $r<.033$ using a different pivot of .01 per Mpc and varying tensor tilt. We do not apply that number at .05 per Mpc.

The [sensitivity table](sensitivity.csv) changes the start while holding each primary fitted $L$ fixed. Some $x_i=15$ tests start at $\kappa_i>1$ beyond the inverse bulk length. They deliberately stress the four-dimensional approximation. Even below one, initialization at a few Hubble frequencies is an assumption. In a full model the state should be inherited from the bulk and the earlier shell dynamics.

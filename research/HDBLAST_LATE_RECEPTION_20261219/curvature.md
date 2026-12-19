# Late reception from curvature on the light rays

[Overview](README.md) · [NumPy solver](curvature.py) · [Earlier wall transport](../HDBLAST_RECEIVER_TIDES_20261219/weyl.md) · [Source response](../HDBLAST_FIRST_ECHO_20261219/curvature.md)

The intrinsic electric Weyl tensor on the receiver can be evaluated directly from null curvature projections. In the comparison with a power-compensated source, the tide difference reverses sign even though both pure null contributions remain negative near the crossing. The mixed projection accounts for the reversal in the perfect-fluid quadrupole.

All numbers below refer to linear scalar harmonics and dimensionless clocks. The solution uses the stiff discharging source, one outward null dust stream in each of two identical gaps and the prior radiation wall model. It computes the response at a finite receiver radius. It supplies no continuation to infinite receiver time.

## Which emission events matter?

Use $u$ for the outgoing label, equal to background emitter age. Put $u_*=0.50490940702548449\ldots$ for the arrival of the first reply at the emitter. The receiver proper time since first light is $\tau(u)$, with $d\tau/du=1/\omega$. Two different boundary data are required to reach a late receiver event.

* The [initial source and core](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) supply the ray that leaves the receiver at first light and returns at $u_*$. Their solution fixes the inner edge of the earlier wall calculation.
* After $u_*$ the inner edge is the emitter itself. Its data include the [returned field and core response](../HDBLAST_FIRST_ECHO_20261219/curvature.md). Every receiver event able to send a signal back to the emitter by $u=0.75$ has label below $0.11$. The late segment cannot have received a *second* response to its own late perturbations.

To construct the power compensation, denote by $\mathcal P$ the difference in source proper power per physical area between the physical emitter and its smooth continuation without a receiver. Take the [local mimic problem](../HDBLAST_FIRST_ECHO_20261219/inverse.md) with zero initial and incoming differences at $u_*$. In the emitting layer prescribe
$$
 C=-\tfrac12\int_{u_*}^u q(u')\,du',\qquad
 F=\mathcal P/\Sigma-(j-8\Sigma)(q+jC).
$$
Here $\Sigma,j$ are unperturbed, and $q$ is the material density gradient potential. Evolve the two curvature triangles with this total drive. The passive marker can be integrated afterwards to obtain the additional drive $F-y_{\rm m}$. Subtracting this extra drive from the physical model gives the compensated model. By linearity and the absence of a further return on this interval, **physical minus compensated** has precisely the mimic source history. This includes the associated normal reaction and geometry. The program propagates that small difference independently. It never subtracts two nearly equal receiver solutions to get it.

## Geometry and shared characteristic data

Label an incoming ray by the outgoing label $s$ of its departure from the wall. Write $R(u,s)$ for its radius and $a_{\rm w}(s)$ for the background wall radius. Let $B=\sqrt{f(u,e)}$, $f(u,R)=1+R^2-\mu(u)/R^2$, $e=1.8$. The geometry obeys
$$
 R(s,s)=a_{\rm w}(s),\qquad \partial_u R|_s=-f/(2B),\qquad
 \mathcal J=\partial_sR>0 .
$$
The program integrates $1/R$ and the corresponding separation equation. In this orientation $k=(B/\mathcal J)\partial_s$ and $l=2\partial_u|_s$. The characteristic domain is
$$
 s_{\min}(u)\le s\le u,\qquad
 s_{\min}(u)=
 \begin{cases}
 0 & u\le u_*,\\
 s_e(u) & u>u_*,
 \end{cases}
 \qquad R(u,s_e(u))=e .
$$
The radial primitive $\mathcal I$ at fixed $u$ has lower limit $s_{\min}(u)$ and measure $(\mathcal J/B)\,ds$. Write $R_0=R(u,s_{\min}(u))$. For $L=\ell(\ell+2)$ the [outgoing optical and Bianchi equations](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) give
$$
 \begin{aligned}
 \sigma&=\sigma_0-\mathcal I w,\\
 R^4V&=R_0^4V_0+\tfrac43(L-3)\mathcal I(R^2w),\\
 \sqrt R\,y&=\sqrt{R_0}\,y_0+
 \mathcal I\left[\sqrt R\left(V/4-b_lw/2-2\mu\sigma/R^4\right)\right] .
 \end{aligned}
$$
Here $\sigma$ is the outgoing optical shear, $V$ the gradient coefficient of $R_{lkki}$, $b_l=-f/(BR)$ and $b=B/R$. Denote the trace-free angular Hessian coefficients of $R_{kikj},R_{likj},R_{lilj}$ by $w,y,z$. The incoming evolution for $w$ uses
$$
 \begin{aligned}
 \mathcal F(u,s)&=\left[\frac{B(u)}{B(s)}\right]^2
 \sqrt{\frac{R(u,s)}{R(s,s)}}\left[\frac{\mathcal J(s,s)}{\mathcal J(u,s)}\right]^2,\\
 \partial_u(w/\mathcal F)|_s
   &=\left(-3by/4-3V/8+3\mu\sigma/R^4\right)/\mathcal F.
 \end{aligned}
$$
It starts from the junction at $u=s$. The remaining outward integrations for $z$ and the optical data use [equation (3) of the receiver derivation](../HDBLAST_RECEIVER_TIDES_20261219/weyl.md), including the $-12\rho\sigma$ term with $\rho=\Sigma j(e/R)^3$.

For $u>u_*$ start these outward integrals with the emitting layer's [curvature jumps](../HDBLAST_TIDAL_BENDING_20261219/extension.md). For example, with $K$ the inner trace-free second form and $Z$ the material shear, $\sigma_0=K+Z$. For $z_0$ use the opposite core projection and the jump $\Sigma(18K-24Z)$. The incoming $w$ at this inner edge is **predicted** by propagation from the receiver. Its agreement with the earlier source solution is a separate numerical test. The two copies of the data at $u_*$ allow different derivatives on either side.

## Receiver projections and clocks

Use $H$ for the background expansion per direction, $\mathscr R$ for the radiation density and $X=H+9/8+\mathscr R$. At the receiver $k=\omega(U+n)$ on the background. The wall-frame coefficients $w_+=w/\omega^2$, $w_-=\omega^2z$ and $y$ obey the [perfect-fluid](../HDBLAST_RECEIVER_TIDES_20261219/weyl.md) or [gas](../HDBLAST_RECEIVER_TIDES_20261219/gas.py) equations. In the quadrupole gas $\Pi$ is three times the anisotropic stress coefficient, and $\Gamma$ is its constant proper relaxation rate. With dot denoting $d/d\tau$, momentum potential $M$ and wall shear $S$,
$$
 \begin{aligned}
 S&=\sigma/\omega-\Pi,\qquad
 \dot\Pi+(2H+\Gamma)\Pi=-2(M+4\mathscr R S)/5,\\
 w_+-w_-&=-4(M+4\mathscr R S+\dot\Pi-H\Pi),\\
 \mathcal E_4&=(w_++w_-+6y)/8+2\mathscr R\Pi .
 \end{aligned}
$$
For the perfect fluid set $\Pi=\dot\Pi=0$ and omit the stress evolution. The script solves the integrated relaxation equation as a linear system when it is present.

The intrinsic electric Weyl perturbation $\mathcal E_4$ is unaffected by a first-order change of coordinates, clock slicing or observer frame because the background induced metric is conformally flat. The angular tensor basis carries a positive factor $1/a_{\rm w}^2$ in an orthonormal frame. The tabulated coefficient multiplies that basis. At fixed harmonic normalization, a sign change is preserved when converting to any fixed nonzero angular component.

For independent checks use the geodesic wall clock. With lapse perturbation $\alpha$ set $T=\int_0^\tau\alpha\,d\tau'$, $S_{\rm geo}=S-T$ and $P_{\rm geo}=HS-y-(9/8+\mathscr R)\Pi-HT$. Then
$$
 \mathcal E_4=(-\dot S_{\rm geo}-P_{\rm geo}+H S_{\rm geo})/2,\qquad
 \delta R^{(3)}_{\rm geo}=4(L-3)P_{\rm geo}/a_{\rm w}^2 .
$$
The code uses the first relation as a residual. Its primary tide calculation uses the algebraic Weyl projection.

For one incident face $\mathcal J_{\rm w}=\Sigma j(e/a_{\rm w})^3\omega^2$. Let $D_{\rm w}$ be the wall displacement along the outgoing ray and $\delta b_e$ its expansion perturbation per direction at the source. The area ratio perturbation on a common emission cut is
$$
 \Delta_A=3\left[\frac eB\,\delta b_e(1-e/a_{\rm w})+\frac{B}{a_{\rm w}}D_{\rm w}\right].
$$
Transport and the clock transformation give the fractional flux difference
$$
 \frac{\delta\mathcal J_{\rm geo}}{\mathcal J_{\rm w}}
 =\frac{F-8\Sigma q}{j}-\Delta_A-2\alpha-T\,\frac{\dot{\mathcal J}_{\rm w}}{\mathcal J_{\rm w}} .
$$
In the four-term decomposition the beam contribution is $-\Delta_A+3HT$ and the frequency contribution is $-q-2\alpha+2(H+\dot X/X-\omega B'/B)T$, where prime means $d/du$. This follows by differentiating $\omega=B/(a_{\rm w}X)$. The source term is $[(j-8\Sigma)(q+jC)+F]/j$ and the age sampling term is $(8\Sigma-j)(C-\omega T)$. For the physical history the clock integral for $C$ starts at launch. The **flux** output includes both incident faces. The **Jgeo** output is per face.

## Numerical checks

Run `python3 -I -B curvature.py` with NumPy and the earlier studies in their sibling directories. The program uses composite Legendre–Gauss–Lobatto quadrature. Panels end at $0.11,0.22,0.39,u_*,0.59,0.65,0.70,0.73,0.75$. The lower radial primitive at $s_e(u)$ is interpolated within the first panel. Smooth extensions into unused parts of quadrature blocks serve only to evaluate integrals. The two outputs have the same background columns **t**, **tau**, **r**, **R**, **om** and **J**, respectively the emission label, receiver age, radius, radiation density, frequency and incident power per face. Shared panel endpoints appear twice.

The checks compare 17 and 23 nodes per receiver panel. The upstream ray and emitter grids are held fixed for this comparison. Cases include perfect-fluid degrees 2 and 4 at rates $0.25,1,4$ and degree 2 gas with $\Gamma=0,3,100$ at unit source rate. The largest absolute receiver refinement difference across the sampled perturbation outputs was below $10^{-9}$ for the full response and $3\times10^{-19}$ for the separately evolved difference. The larger full discrepancy came from fast relaxation. These are numerical comparisons, with no certified error enclosure.

For the unit-rate fluid quadrupole the full flux **perturbation** crosses zero at $u\simeq0.22911313$, before first return. At late times the differences between the two source models give

| Emission label | $\Delta w_+$ | $\Delta w_-$ | $\Delta y$ | $\Delta\mathcal E_4$ | $\Delta$ flux |
|---|---:|---:|---:|---:|---:|
| 0.73 | $-7.72125\times10^{-12}$ | $-7.73151\times10^{-12}$ | $2.36328\times10^{-12}$ | $-1.59133\times10^{-13}$ | $2.37422\times10^{-15}$ |
| 0.75 | $-5.88021\times10^{-12}$ | $-5.88519\times10^{-12}$ | $3.21271\times10^{-12}$ | $9.38855\times10^{-13}$ | $4.35328\times10^{-16}$ |

The mixed contribution overtakes the two pure terms. The interpolated zero occurs at $u\simeq0.73350948$, $a_{\rm w}\simeq38.998$, $\tau\simeq5.474$. The full physical tide stays positive at both endpoints. The difference in geodesic spatial curvature has an earlier zero near $u=0.725294$. The tide difference changes sign between 0.73 and 0.75 in all nine tested configurations. This is a result about a specified counterfactual in the linear model. It does not imply that a physical receiver can isolate such a small term or that the sign pattern survives unknown source or wall dynamics.

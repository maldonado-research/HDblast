# Reconstructing the tide at the receiver from two emitter histories

[Study overview](README.md) · [Identifiability experiment](inverse.md) · [Forward curvature](curvature.md) · [NumPy program](inverse_weyl.py)

The two histories that determine the incoming shear also determine the **returning null curvature** on the receiver segment. This can be done directly, without differentiating either input or the recovered shear. The curvature at the two ends of one ray can differ substantially. The inputs are measured on the emitter. The recovered signal refers to an earlier event on the receiver.

Use the [same comparison](inverse.md), one scalar harmonic of degree $\ell\ge2$, common prehistory and a known spherical background. The only free local perturbation beyond the passive dynamics is the additive drive $f$ in $F=y_{\rm m}+f$. All perturbation variables below are differences from the smooth reference. Denote the power difference per physical area at equal emitter age by $\mathcal P$, reserving $P$ for the core Weyl projection. Let $\mathcal E$ be the intrinsic electric Weyl difference on the emitter. All tensor coefficients multiply the trace-free angular Hessian in the local orthonormal frame on the sphere of the indicated radius.

## Recover the emitter side of the ray

Use the [core conventions](../HDBLAST_UNEVEN_LAUNCH_20261219/core.md). In the static AdS frame write $k=U+n$, $l=U-n$ with $n$ pointing to larger radius. Write $w_c,z_c,y_c$ for the tensor coefficients of $C_{kikj},C_{lilj},C_{likj}$ in the core and $V_c,\bar V_c$ for the gradient coefficients of $C_{lkki},C_{klli}$. At the emitter, $K$ denotes the trace-free inner spatial second form coefficient, $Z$ the material shear, $a=e/A$, $c=A/e$, $A=\sqrt{1+e^2}$, $d=c-a$. By the timelike and spatial Gauss equations the intrinsic time-time and spatial tidal contractions are
$$
 A_{\rm t}=(w_c+z_c+2y_c)/4-aK,\qquad
 A_{\rm s}=y_c+cK .
$$
Indeed the background second form has $K_{UU}=-a$ and $K_{ij}=c\delta_{ij}$. The trace-free part of the spatial contraction of the bulk curvature equals $y_c$ by the angular Einstein equation. Four-dimensional Weyl subtraction takes the half-sum of $A_{\rm t}$ and $A_{\rm s}$. Thus
$$
 w_c=8\mathcal E-z_c-6y_c-4dK .
$$
In contrast, the input $\mathcal P$ enters the material equations through
$$
 C_{\rm age}=-\tfrac12\int_{u_*}^u q(t)\,dt,\qquad
 F=\mathcal P/\Sigma-(j-8\Sigma)(q+j C_{\rm age}) .
$$

The outgoing core wave is needed here. To find it, transport **both** null projections. On the core triangle $u_*\le u\le v\le U$ use
$$
 r=\tan\left(\arctan e+\frac{u-v}{2A}\right),\quad
 k=\frac{2A}{\sqrt{1+r^2}}\partial_u,\quad
 l=\frac{2A}{\sqrt{1+r^2}}\partial_v,\quad
 a_r=\frac{r}{\sqrt{1+r^2}},\quad c_r=1/a_r,\quad
 D_r=\frac{\ell(\ell+2)-3}{r^2}.
$$
With this orientation the vacuum Bianchi equations become
$$
 \begin{aligned}
 kV_c&=(a_r-4c_r)V_c+4D_r w_c/3,\\
 ky_c&=V_c/4-c_r(y_c-w_c)/2,\\
 lw_c&=(2a_r-c_r/2)w_c-3c_r y_c/2-3V_c/4,\\
 l\bar V_c&=(4c_r-a_r)\bar V_c+4D_r z_c/3,\\
 kz_c&=(c_r/2-2a_r)z_c+3c_r y_c/2-3\bar V_c/4 .
 \end{aligned}
$$
These follow from the [angular Bianchi projections](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) with zero mass and dust. The static frame satisfies $\nabla_k k=\nabla_l k=a_r k$ and $\nabla_l l=\nabla_k l=-a_r l$. Differentiating the two $k$ slots and one $l$ slot adds $a_rV_c$ to the first equation. The two $k$ slots add $2a_r w_c$ to the third. Interchanging the null directions flips the signs of both $a_r$ and $c_r$, giving the last two equations. The symmetric mixed projection $y_c$ is unchanged.

The fields transported by $k$ start at zero on $u=u_*$. The fields transported by $l$ take their data at $v=u$ from the formula for $w_c$ above and $\bar V_c=-2(M+P)$. With $D=D_e$ the emitter identities are
$$
 M=\frac{2D y_c-E}{3c},\qquad P=M-\frac{V_c}{2},\qquad
 K=-\frac{\kappa+3M/2}{D},\qquad
 Z=-\frac{\theta+3c b_K-3P/2}{D} .
$$
Evolve the [surface system](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md) and $\dot E=-\ell(\ell+2)P/e^2$ from zero. Integrate the passive marker equation $\dot y_{\rm m}=\rho(\nu/4-y_{\rm m})$ with known rate $\rho$ and subtract $y_{\rm m}$ from $F$ to find $f$.

This construction fixes the curvature just outside the emitting layer. The [junction relations](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) supply all four gap fields there,
$$
 \begin{aligned}
 w_g&=w_c+\Sigma(18K+24Z),\qquad \sigma_g=K+Z,\\
 V_g&=V_c+8\Sigma(b_K+q),\qquad y_g=y_c+2\Sigma K .
 \end{aligned}
$$

## Follow the ray back to the receiver

At fixed arrival label $v$ integrate the [gap equation for $w$](curvature.md) backwards in $u$ from $w_g(v)$ to $u_*$. At each $u$ the other three fields follow by outward radial integration from the emitter to the ray of interest. For example, $R^4 V$ starts at $e^4V_g$ and gains the integral of $4[\ell(\ell+2)-3]R^2w/3$ in outgoing affine distance. The resulting $w(u_*,v)$ provides data for the earlier strip. Continue integrating backwards there to the intersection $u=s(v)$ with the receiver. In this strip $\sigma,V,y$ start at zero difference on $v=u_*$. The procedure uses the spherical trajectory of the wall, without its perturbative response law.

The returned array names distinguish the endpoint and frame.

| Output | Meaning for arrival at emitter age $v$ |
|---|---|
| **u** | Emitter event $u=v$ |
| **extra** | Extra local drive $f(v)$ |
| **emitter_w** | Gap-side curvature difference $w(v,v)$ at the emitter |
| **s** | Outgoing source label $s(v)$ of the receiver event |
| **age** | Receiver proper time since first light, $\tau(s)=\int_0^s ds'/\omega(s')$ |
| **omega** | Wall-frame frequency of the source-normalized $k$, $\omega=ds/d\tau$ |
| **wall_w** | Curvature difference $w(s(v),v)$ in source affine normalization |
| **rest_w** | The same difference divided by $\omega^2$ in the receiver frame |
| **wall_G** | Outer shear difference $\sigma/R^2$ at the receiver in affine metric variables |

The conversion follows from $k=\omega(U_{\rm w}+n_{\rm w})$ on the background wall and the two $k$ slots. The frequency, age and intersection are [background quantities](../HDBLAST_RECEIVER_TIDES_20261219/weyl.md). Their first-order shifts cannot change the projected curvature to this order, since the background trace-free projection vanishes. The rest-frame result remains a difference relative to the comparison evaluated on that trajectory. The total null tide requires adding the reference back. Computing the intrinsic Weyl tensor of the wall also requires other curvature projections.

## Scope and checks

For fixed degree and smooth bounded geometry the core integral system has a unique continuous response to compatible data. In the norm weighted by $\exp[-\gamma(u+v)]$ each time or radial integral costs at most a coefficient bound times $1/\gamma$. The surface norm uses $v=u$. The direct boundary terms act only from the surface and $k$-transported variables into the $l$-transported ones. Thus their linear map squares to zero, and two iterations give a contraction for large $\gamma$. For the backwards gap calculation use $\exp[-\gamma(v-u)]$ instead. Outward radial and reversed time integrations both increase $v-u$ along their integration direction, so the same integral bound holds. The strip starts from the already recovered triangle and $s(v)$ increases, keeping each integral in the domain. This yields uniqueness and continuous dependence in the reduced system for prescribed compatible histories. It proves no uniform bound over $\ell$ and assigns no unique physical cause to the recovered curvature. It does not guarantee that arbitrary noisy data describe an Einstein solution.

Run `python3 -I -B inverse_weyl.py` with NumPy. The test uses 31 Legendre–Gauss–Lobatto nodes. To generate an independent synthetic electric history, the test obtains $z_c$ from the [forward core identity](../HDBLAST_UNEVEN_LAUNCH_20261219/core.md) involving the derivative of $M+P$ and then uses Gauss. The reconstruction itself uses only values of $\mathcal P,\mathcal E$. Separate tests interpolate [metric histories](echo.py) onto the Legendre grid, including the local mimic and the mixed additive drive in the [inverse experiment](inverse.md).

For the perfect-fluid quadrupole at unit rate, the event $v=0.78910003014915$ gives $w_g\simeq-0.005944868716$. The corresponding receiver event has $s\simeq0.09857769480605$, $\tau\simeq0.321532614223$ and $\omega\simeq0.293177480354$. There $w\simeq-0.0005169626231$ and $w/\omega^2\simeq-0.006014477827$. Across the nine benchmark configurations the largest absolute discrepancy for the recovered emitter or wall curvature in the curvature test was below $4\times10^{-15}$. The largest discrepancy in the mixed and mimic tests was below $4\times10^{-14}$. These are numerical comparisons for synthetic histories with a known reference, without observational data or a certified error bound.

## Sensitivity to input errors

[The second sensitivity calculation](noise_weyl.py) uses the same [independent bounds per input sample](inverse.md), now on Legendre nodes. On 37 nodes the maximum error in the reconstructed wall shear is about $0.0018974\epsilon$, close to the metric inversion on a different grid. For the same two gas templates the input budget for a reconstruction error of half their separation is $6.64\times10^{-5}$ for shear, $1.49\times10^{-4}$ for source-normalized wall curvature and $1.53\times10^{-4}$ for receiver-frame curvature. The latter criterion tolerates about 2.3 times the input error of the shear criterion. This compares particular maximum-norm decision rules on the **same** two input histories. It establishes neither optimality nor extra independent information. Changing the frame weights different times differently.

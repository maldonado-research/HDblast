# Does an earlier pulse gain ground after both are in flight?

A speed that varies with time can produce an early arrival. There is a stricter test. Launch two separate, distinguishable probes at the same center on the same background, then measure where each outward front is at the **same two later clocks**. In the model an earlier pulse covers more angle between those observations. A single freely available shell speed gives the same angular increment to both.

See [the overtaking test](order.md) for a position-dependent counterexample and a stronger comparison with shifted centers.

## A finite test of the propagation law

Use a comoving angular ruler along a fixed great circle. Take $e_1<e_2<f_1<f_2$ in shell conformal time. The ideal outer edge of influence for launch $i$ at clock $f_j$ is $\rho_i+\Theta(e_i,f_j)$, before wraparound. Each cap radius $\rho_i$ is fixed for that probe but need not be the same in the two experiments. Simultaneous onset across the interior of each cap and arbitrarily close to its edge is assumed. Later emission inside the same cap cannot get ahead of the envelope. The [onset result](source.md) supplies a conditional connection to the support of a tensor response. This test uses a spatial array or repeated angular scans. A pair of stationary detectors alone supplies the [different timing test](enclosure.md).

Write $X_{ij}$ for the measured angular edge. Define

$$
 \mathcal C=(X_{12}-X_{11})-(X_{22}-X_{21}).
$$

Adding any $u_i+v_j$ to the data has no effect. This cancels the two source radii, a separate angular origin per launch and a common angular zero error per observation. It also cancels any angular reach of the form $\int_e^f c(t)dt$, even for unknown, time-dependent positive $c$. This comparison assumes the same nondispersive, spatially homogeneous and isotropic propagation law is available to both pulses from the start. A single common monotone reparametrization of the clocks preserves the comparison when it labels the same physical events.

## Why the predicted sign is strict

Assume the [regular matched region](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md) and [interior optimal ray](../HDBLAST_ECHO_GEOMETRY_20261213/optimum.md) for every endpoint pair in the rectangle. Use the [ray variables](../HDBLAST_FIRST_SIGNAL_20261214/geometry.md). Let $\lambda=\log h_e>0$ and $\gamma=-\log h_f>0$, with $h=d\theta/dx$. Let $T$ be the meridional Jacobi field along the ray, normalized by $T(0)=0$, $T'(0)=1$ in angle. It measures separation of neighboring launch directions. At fixed starting clock and varying launch, $Y_\lambda=hT$. Differentiate the condition $Y(f)=0$ and use $Y'_x(f)=(h_f^2-1)/2$ to get

$$
 \partial_f\lambda\big|_e=\frac{1-h_f^2}{2h_f T_f}=\frac{\sinh\gamma}{T_f}.
$$

The [endpoint variations](../HDBLAST_ANGULAR_RESOLUTION_20261214/correction.md) are $\Theta_e=-\cosh\lambda$ and $\Theta_f=\cosh\gamma$. Hence

$$
 -\Theta_{ef}=\frac{\sinh\lambda\,\sinh\gamma}{T_f}>0,\qquad
 \boxed{\mathcal C=\int_{e_1}^{e_2}\int_{f_1}^{f_2}
          \frac{\sinh\lambda\,\sinh\gamma}{T_f}\,df\,de>0.}
$$

The integral refers to ideal fronts. The mixed derivative changes sign if one reverses the convention for the contrast. No limit of small experimental time differences is required. Equivalently, at fixed reception time the angular speed of the edge decreases as the launch time advances. Geometric focusing and both incidence angles enter the effect.

The same identity links two measurable aspects of a calibrated wave in principle. On a smooth two-parameter family of reaches, put $b_e=1/(-\Theta_e)$. The transverse screen volume from the [earlier calculation](../HDBLAST_FIRST_SIGNAL_20261214/geometry.md) obeys

$$
 \mathcal A
 =\frac{a_f^3\sin^2\Theta}{b_e^3}\,
 \frac{\sqrt{\Theta_e^2-1}\sqrt{\Theta_f^2-1}}{-\Theta_{ef}} .
$$

Together with the [cap coefficient](source.md), this predicts the leading amplitude per unit calibrated drive from timing and shell geometry. It requires the actual reach with source offsets removed, derivatives in conformal coordinates and nonzero incidence. Four positions alone give only the integral. The inverse formula is poorly conditioned near grazing.

## A size bound without integrating any particular ray

Choose $e_1=0$, $e_2=.030$, $f_1=.056$, $f_2=.096$ relative to the shell event $s=3.4$. Then $L=f-e\le .096$. All subintervals lie inside the archived window through $s=3.9$. Here $0.008<A<0.034$, in addition to the [optical bounds](cones.md). For $L\le .1$ the [parabolic bound](../HDBLAST_FIRST_SIGNAL_20261214/geometry.md) gives $Y_m<.00430 L^2$, $.9932\le h^2<1.0069$ and

$$
 .0079<D=G_y/2\le .034,\qquad 0\le G-1\le .000293 L^2 .
$$

For example $D\ge A-2.045Y_m$, and $G-1\le2AY_m$. With $u=x-e$ use $2Y'=h^2-G$ and $(h^2)'=-2Dh^2$ to write

$$
 \begin{aligned}
 h_e^2-1&=\langle G-1\rangle+2\int_0^L(1-u/L)Dh^2\,du,\\
 1-h_f^2&=-\langle G-1\rangle+2\int_0^L(u/L)Dh^2\,du .
 \end{aligned}
$$

The average is over the flight. Each left side lies between $.00781 L$ and $.03427 L$. Divide by $2h_e$ or $2h_f$ to place both hyperbolic sines between $.00388 L$ and $.0172 L$. From $T''=kT$, $1.6<k<1.8$ and $L\le\Theta\le1.000001L$, comparison with the constant solutions gives $L\le T_f<1.004 L$. In particular

$$
 .0000148 L<-\Theta_{ef}<.00030 L .
$$

The rectangle has area $.0012$ and mean duration $.061$, so the predicted contrast is between **1.08336 and 21.96 nanoradians** under these assumptions.

## Tighter bounds and independent checks

For each of the 56 archived combinations, [fronts.py](fronts.py) splits each of the four flights at the interior background panel boundaries. It applies the [rational moment bounds](enclosure.md) with the actual fixed $L$ in the denominators, including the possible variation of panel widths with initial radius. In the contrast, the four shell flight times cancel exactly. Combine lower bounds on the two positive excesses with upper bounds on the other two, and reverse choices for the upper endpoint.

The [resulting bounds](front_bounds.csv) in units of $10^{-15}$ radians place every case within **1.890299 to 17.717651 nanoradians**. Some intervals overlap. Each measurement error contributes with coefficient of magnitude one. If each residual error is bounded by $\epsilon$, then $|\delta\mathcal C|\le4\epsilon$. To keep the model prediction positive under these errors one needs $4\epsilon<1.890299$ nanoradians. To separate the model and zero after expanding **both** intervals by $4\epsilon$ one needs $8\epsilon<1.890299$ nanoradians, or below about $0.236$ nanoradian per position as a sufficient target.

On four time-dependent reduced backgrounds the [checks](fronts.csv) use three routes. The first solves the launch condition at the four corners. The second integrates the positive Jacobi expression over the full rectangle by product Gauss quadrature with four and six nodes per direction. The third uses the [seventh-order shell formula](cones.md) at each corner. All values below are nanoradians.

| Incident history | Reflection | Four rays | Jacobi integral | Shell formula |
|---|---:|---:|---:|---:|
| 0 | −0.30 | 4.226245 | 4.226245 | 4.226227 |
| 0 | +0.30 | 7.726195 | 7.726195 | 7.726163 |
| 1 | −0.30 | 3.718513 | 3.718513 | 3.718497 |
| 1 | +0.30 | 6.783326 | 6.783326 | 6.783297 |

The first two computations share a geometry and ray integrator. The third bypasses the ray integrator. These are consistency checks in dimensionless coordinates. The waveform grid cannot localize the edge to this precision. A radius that changes within a launch, pulse-dependent delay, an amplitude threshold, lensing in an inhomogeneous medium, propagation with memory, multiple speeds or dispersive response can invalidate the simple comparison. A positive result alone would not identify an extra dimension or its role in cosmology.

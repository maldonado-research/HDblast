# A receiving shell with reversible memory and delayed heating

[Results](README.md) · [Energy criteria](reserve.md) · [Expansion test](onset.md) · [Independent formulation](uniform_delay.md)

## What is fixed

Use the [five-dimensional Einstein–scalar equations, units and junctions](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md) and [finite internal rotation](../HDBLAST_ANGULAR_RESPONSE_20261228/model.md) with the [degree-five partner](../HDBLAST_ANGULAR_RESPONSE_20261228/pair.md). The shells remain round. Take the two preparations from the three-point comparison in [the previous edition](https://doi.org/10.5281/zenodo.25702407). In the order (material stiffness, amplitude reflection, initial angle in radians) these are A $(0,0.00175,3.16\times10^{-9})$ and B $(200,0.05,10^{-12})$. Their energy agrees at launch. Their later incident signals, reflected fractions and material parameters may differ. In each comparison the two preparations receive the same new memory and heating parameters. We do not refit their angles or reflection amplitudes.

In outgoing coordinates the gap metric is $ds^2=-aHdu^2-2a\,du\,dr+r^2d\Omega_3^2$, $H=a(1+r^2-m/r^2)$, with source proper age $u$. Initially $s=1.8$, $s'=0$, $m=8$, $R=2$, zero bulk scalar data and positive source clock velocity adjusted as in the previous calculation. The scalar has two copies in each of degrees seven and five. All scalar norms sum over the four coefficients. The metric, emitter, its normal force, outgoing wave, returning wave and both shell motions evolve together. Units set the AdS radius to one. The wave can return to the source within the gap. We impose no extra flux of matter into an unmodeled exterior.

## Law at each of two identical faces

Write receiver proper time as $\tau$, $k=\dot R/R$, $C=d\tau/du=a_R R(\sigma+k)$. An overdot means $d/d\tau$. For receiver velocity $U$ and outward normal $n$ define the area-scaled incident and returned waves
$$
 A=R^{3/2}(U-n)\Phi/2=R^{3/2}(2\Phi_u-H\Phi_r)_R/(2C),\qquad
 B=R^{3/2}(U+n)\Phi/2=R^{5/2}(\sigma+k)\Phi_r|_R/2 .
$$
Here $A,B$ denote waves, distinct from the preparation labels. Start with $X=0$. Use
$$
 \dot X=-\gamma X+\sqrt{2\gamma}A,\qquad D=A-\sqrt{2\gamma}X,\qquad B=\eta D.
$$
For $\gamma>0$ the steady transfer function is $\eta(i\omega-\gamma)/(i\omega+\gamma)$. Its modulus is $|\eta|$ at every real frequency. For $\gamma=0$ use $B=\eta A$. A phase shift at fixed power reflectance can change when energy returns and how the emitter responds. Reflected **finite-time** energies need not agree. The test changes the response of the absorption channel as well. It cannot isolate reflection from all heating effects. This is a causal single-pole filter on area-scaled waves, with no assumption of a constant time shift.

For $D_\Omega=\sum_j j(j+2)|\Phi_j|^2$, the flux into one face and its normal stress are
$$
 J=(|A|^2-|B|^2)/R^3,\qquad P=(|A|^2+|B|^2)/R^3-D_\Omega/(2R^2).
$$
The two-face storage energy $W=2|X|^2$ and dissipated power $I=2(1-\eta^2)|D|^2$ give $\dot W+I=2R^3J$. A transient negative net current is allowed. Define pressureless reserve $Y$ and radiation energy $E=R^3\rho$, all per unit solid angle. Initially $Y=E=0$. A fraction $f$ enters the reserve. It releases $L=hY$ without a ceiling or $L=\min(hY,kP_*(R))$ with a ceiling. Then
$$
 \dot Y=fI-L,\quad \dot E+kE=(1-f)I+L,\quad
 E+Y+W+\int_2^R r^2\rho(r)dr=\int_0^\tau 2(|A|^2-|B|^2)dt .
$$
Since $0\le f\le1$, $h,\gamma,P_*\ge0$, $|\eta|\le1$ and $k>0$, the stores and radiation stay nonnegative. The return and work terms are counted explicitly. No energy can be withdrawn from a later input. This establishes passivity for this energy accounting. It gives no microscopic wall action or entropy law.

## Gravity and charge

With $\delta=(W+Y)/R^3$ and $\sigma=9/8+\rho+\delta$, the material pressure including tension is $-9/8+\rho/3$. Per interior,
$$
 k^2=\sigma^2-1-R^{-2}+m_R/R^4,\qquad
 \dot m_R=-4R^4(\sigma J+kP),\qquad
 \dot k=R^{-2}-2m_R/R^4-\sigma(4\rho+3\delta)-2P .
$$
The last relation follows by differentiating the first and using the balances. We integrate it separately to check the expanding root. The total charge balance includes the integrated current $R^{3/2}\sum_j\Phi_j\times(A_j-B_j)$ on each face for the rotation of the two scalar copies. We count the transfer required of the receiver. A physical theory must specify a carrier for it or implement compensating currents between faces. The pressureless assignment for both stores is an assumption.

## Matching a prescribed radiation curve

With full routing $f=1$ and $hY\ge kP_*$ from launch,
$$
 \frac{d(R^4\rho)}{dR}=P_*(R).
$$
Thus a common ceiling and common zero initial radiation erase the input dependence of $\rho(R)$. A radius law uses the instantaneous intrinsic spatial curvature $6/R^2$ on the round shell and its expansion. Equal radius need not mean equal age. Equal radiation need not mean equal total stress.

For a candidate fully saturated solution, set $Y_*(t)=\int_0^t(I-kP_*)dt'$. If it is nonnegative, the least constant release rate that supports this **same trajectory** is
$$
 h_* = \sup_{t} k(t)P_*(R(t))/Y_*(t).
$$
Take zero over zero as zero, positive over zero as infinite. Necessity follows from the pointwise limit, sufficiency by substitution into the coupled equations. This is conditional on a regular candidate solution. The measured maximum on a finite grid is only a diagnostic. A trajectory after a shortfall generally has different input and gravity. It cannot be used to infer the fully saturated threshold. The [storage analysis](reserve.md) also gives exact tests on fixed inputs and the explicit primitive and peak radius for $P_*=b[1-(2/R)^4]^4$.

For the flexible test, tabulate $Q_*=R^4\rho$ and $Q_*'=I/k$ from the 320-cell immediate B run at 111 equally spaced radii from 3 to 4.1. Fit a cubic Hermite interpolant. For each segment of length $d$, the quadratic derivative has Bernstein coefficients $Q_i'$, $3(Q_{i+1}-Q_i)/d-Q_i'-Q_{i+1}'$, $Q_{i+1}'$, all positive in the stored table. Use constant final slope after 4.1. Below 3 put $x=R-2$, $v=Q_*(3)$, $c=5v-Q_*'(3)>0$ and $Q_*=x^5[v+c(1-x)]$. Its derivative $x^4[5(v+c)-6cx]$ stays nonnegative and joins continuously. Use $P_*=Q_*'$ in both runs. Near launch $I$ rises quadratically, the reserve cubically and $kP_*$ quartically, so a positive finite rate can satisfy the limit locally.

This curve was trained on B and requires a flexible material. The other run receives only the same fixed table and its own current state. There is no live access to the other experiment. Compare the simple ceiling and failed variants before interpreting the fit. The [numerical checks](checks.md) separate the finite-grid evidence from the conditional argument.

# Could a detector report a false overtake?

**Yes.** A threshold tracks a chosen signal level. The geometric front tracks the boundary of possible influence. Two pulses with a fixed true gap of −2.14 nanoradians can give readings of −1.70 and then +3.60 nanoradians. Even three different thresholds can all indicate the same wrong order change. Under a calibrated response model the *amount* by which the readings move between levels recovers the correct order.

The examples below are one-dimensional controls. They test measurement logic. The [five-dimensional pulse](../HDBLAST_COMPACT_PULSE_20261214/source.md) motivates the exponent, but its leading asymptotic expansion alone cannot certify this detector model at any finite angular depth.

## A local control with a finite aperture

Use the [published placement](../HDBLAST_COMPACT_PULSE_20261214/order.md). The launches occur at $e_1=0$ and $e_2=.030$, with centers $c_1=0$, $c_2=.03000000214$ radians and common radius $\rho=.4/47$. Let the right-moving edges travel at unit angular speed in conformal time,

$$
 X_i(f)=c_i+\rho+f-e_i,\qquad
 g(f)=X_1(f)-X_2(f)=-2.14\times10^{-9}\ {\rm rad}.
$$

Use distinguishable traces. At angular position $x$ the magnitude in trace $i$ is $A_i(f)\phi(X_i-x)$, with positive scale $A_i$. Choose $p=33/2$, $w=.004$ radian and

$$
 \phi(u)=
 \begin{cases}
 0 & u\le0,\\
 (u/w)^p & 0<u\le w .
 \end{cases}
$$

For a compact pulse continue the power multiplied by a smooth cutoff equal to one through $w$ and zero from $2w$ onwards. Its initial support fits inside the source patch because $2w<2\rho$. With constant scale this solves the right-moving transport equation. A decreasing scale gives local damping $-(\partial_f\log A_i)$ or can represent loss in the readout. The exponent applies to amplitude. Averaging power, or averaging a signed tensor before taking its magnitude, requires a different analysis.

A receiver at $y$ averages **magnitudes** on $[y-h,y+h]$ with $h=.002$ radian. Set $D=X_i+h-y$. For $0\le D\le\min(2h,w)$ a direct integral gives

$$
 M_i(y)=\frac{A_i}{2h}\int_0^D(u/w)^p\,du
       =C_iD^q,\qquad q=p+1=17.5,\qquad C_i=\frac{A_i}{2h q w^p}.
$$

For $D\le0$ the result is zero. A positive aperture adds one to the exponent here because only part of the box overlaps the signal. More generally a normalized aperture whose weight at distance $s$ from its left edge equals $K s^a$ over the overlap, $a>-1$, gives $K A_i w^{-p}\mathrm B(a+1,p+1) D^{p+a+1}$ by the beta integral. This includes the special case $a=0$. A noncompact spatial response can itself erase the support edge.

Define $Y_i(\theta)$ as the **outermost** angular position reaching level $\theta>0$ in the observed snapshot. Use levels attained within the displayed power regime. Then

$$
 Y_i(\theta)=X_i+h-(\theta/C_i)^{1/q},\qquad
 Y_1-Y_2=g+(\theta/C_2)^{1/q}-(\theta/C_1)^{1/q}.
$$

The aperture offset $h$ cancels. The depth difference generally remains.

## Three reproducible controls

In each control use the same low level for both pulses and both clocks. For nominal depth $b_0$ the low level is $\theta_0=b_0^q/(2h q w^p)$. The other two levels are $(5/4)^q\theta_0$ and $(3/2)^q\theta_0$. All six pairs of edges lie within the calibrated part of the profile at all three levels. The data below are **earlier minus later** in nanoradians.

| Control | Clock | Low | Middle | High | Corrected |
|---|---:|---:|---:|---:|---:|
| Differential attenuation | .036 | −1.70 | −1.59 | −1.48 | −2.14 |
| Differential attenuation | .096 | +3.60 | +5.035 | +6.47 | −2.14 |
| Shared attenuation | .036 | −0.64 | −0.265 | +0.11 | −2.14 |
| Shared attenuation | .096 | +0.86 | +1.61 | +2.36 | −2.14 |
| Matched pulses | .036 and .096 | −2.14 | −2.14 | −2.14 | −2.14 |

**Differential attenuation.** Set $b_0=h$, so $\theta_0\simeq3.083\times10^{-7}$ in the chosen amplitude units. Keep $A_1=1$ and set $A_2=(1+\delta/h)^{-q}$ with $\delta=.44$ and $5.74$ nanoradians at the two clocks. The loss in the second trace is about 3.85 and 50.22 parts per million. These factors can be joined by a smooth nonincreasing gain. The low readings fall inside the respective two bounds in the first row of the [earlier order table](../HDBLAST_COMPACT_PULSE_20261214/order.csv). The gains were selected to illustrate this ambiguity. Matching two marginal intervals does not establish a match to a particular full trajectory.

**Shared attenuation.** Take $b_0=h/2$, so $\theta_0\simeq1.663\times10^{-12}$. Let both pulses experience the same attenuation, with factor one through $.036$ and $2^{-q}$ at $.096$. A nonnegative damping rate of $q\log(2)/.060$ between observations achieves this. Give the second pulse a fixed launch factor of $(1+1.5\times10^{-6})^{-q}$, a deficit of about 26.25 parts per million. The first trace reaches the low threshold at depth .001 and then .002 radian. The second needs a further 1.5 and then 3 nanoradians. This example uses a large shared loss and a small fixed mismatch.

**Matched pulses.** Remove only the fixed mismatch. The readings recover the actual gap at every level. A stronger safeguard holds for identical initial scale and shape under the shared local equation $(\partial_f+\partial_x)F_i=-\lambda(f,x)F_i$, with $\lambda\ge0$. At the same $(f,x)$ both solutions follow the same backward characteristic to $e_2$. The earlier pulse also experiences a further loss between $e_1$ and $e_2$. Since $X_2>X_1$ and $\phi$ increases up to $w$, one has $F_2\ge F_1$ pointwise wherever $X_2-x\le w$. If the entire aperture at the first trace's crossing lies in this strip, any common nonnegative averaging kernel preserves the inequality. The second trace reaches the same level there or farther out. This sufficient control requires identical launch scale and calibrated common response.

[threshold.py](threshold.py) squares the positive levels to reduce the half-integer powers to rational arithmetic. It searches the rising branch and verifies the exact equalities at each crossing before converting to the decimals in [threshold.csv](threshold.csv). The 0.001 nanoradian search increment is an arithmetic convenience for these constructed values.

## Recovering the edge under calibrated assumptions

Let $z=(\theta/\theta_0)^{1/q}$, $S=X+h$ and $b=(\theta_0/C)^{1/q}$. On the ideal response curve $Y=S-bz$. Two levels $z=1,r$, $r>1$, give

$$
 \widehat S=\frac{rY(\theta_0)-Y(r^q\theta_0)}{r-1}.
$$

No amplitude calibration is needed for this identity when the scale is common to both levels on that trace. Subtract $\widehat S_2$ from $\widehat S_1$ to remove a common aperture offset. With $r=3/2$ the intermediate position at $z=5/4$ must be the midpoint of the other two. A violation beyond error bars rejects the fitted response. Passing the midpoint check alone cannot validate extrapolation to zero. Real instruments would also need the dynamic range to span the ratio $(3/2)^{17.5}\simeq1207$ in amplitude.

**A finite error bound.** Suppose the noiseless response is zero outside the support enlarged by the aperture. Require an independently justified bound $(1-\epsilon)CD^q\le M\le(1+\epsilon)CD^q$ through a known depth covering all crossings, with $0\le\epsilon<1$. Suppose the additive error is bounded by $\nu\theta$ at level $\theta$, $0\le\nu<1$, throughout the relevant scan including the exterior. Let each reported crossing have an additional angular error at most $\eta$ including sampling uncertainty. Define

$$
 L=\left(\frac{1-\nu}{1+\epsilon}\right)^{1/q},
 \qquad U=\left(\frac{1+\nu}{1-\epsilon}\right)^{1/q}.
$$

At $D<bzL$ the measured signal is below threshold. At $D>bzU$ inside the calibrated strip it is above threshold. Scanning inwards from outside therefore brackets the first crossing even without monotonic noise. The measured $y_z$ must satisfy

$$
 y_z-\eta+bzL\le S\le y_z+\eta+bzU .
$$

Intersect these linear inequalities over all levels with $b>0$ and the independent depth restriction. An empty intersection rejects the assumed model and calibration. Given separate feasible intervals for $S_1,S_2$, subtract opposite endpoints to bound the signed gap. A reversal requires a strictly negative interval at the first observation and a strictly positive one at the second. Include any different aperture offsets or coordinate errors before testing signs.

For two levels with $rL>U$ and valid coverage through $brU$, the explicit bound is

$$
 b\le b_{\max}=\frac{y_1-y_r+2\eta}{rL-U},\qquad
 |\widehat S-S|\le\frac{(r+1)\eta+r b_{\max}(U-L)}{r-1}.
$$

Indeed each crossing has the form $S-bz\xi_z+\delta_z$ for $L\le\xi_z\le U$, $|\delta_z|\le\eta$. Subtract the two readings to bound $b$ and substitute both into the intercept. These bounds may be used only after checking the rising-branch assumption and finite-depth coverage. A threshold first reached on an unrelated feature invalidates the argument.

For an illustrative calibration take $r=1.5$, $\epsilon=\nu=10^{-7}$, $\eta=.02$ nanoradian and $y_1-y_r\le1{,}000{,}004$ nanoradians per trace. Using $L\ge1-1.15\times10^{-8}$ and $U\le1+1.15\times10^{-8}$ bounds $b$ by $2{,}000{,}009$ nanoradians and $rbU$ by .0031 radian. The sum of the two edge errors is below **0.477 nanoradian**. This would preserve the signs for true gaps at least as large as the [predicted margins](../HDBLAST_COMPACT_PULSE_20261214/order.md), assuming no other errors. These requirements are illustrative. No such relative remainder, noise level, or spatial sampling ability is established for the physical waves. In particular the angular range modeled in this example is much wider than the predicted gap.

## Why the leading power alone is insufficient

Even exact outermost readings at many positive levels can fail to identify an edge. In the box control choose $D_0$ smaller than the depth of every measured crossing. Use the original inward coordinate $u=X-x$. Alter the signal in $0<u<D_0$ only. For any chosen $0<d<D_0/2$, replace $u_+^p$ by $(u-d)_+^p$ through $D_0/2$. Smoothly blend back to the original by $3D_0/4$ using a convex combination. Restore the missing integral by adding a nonnegative smooth bump supported strictly between $3D_0/4$ and $D_0$. Keep the original amplitude factor.

The true edge moves inwards by $d$ with the same onset exponent and leading coefficient. Every box integral at depth $D_0\le D\le\min(2h,w)$ stays exactly the same because it includes the full modified layer. Smaller depths cannot reach the selected thresholds because the cumulative integral is nondecreasing and its value at $D_0$ is below them. Thus even a continuum of thresholds with a positive lower cutoff in this range gives the same outermost readings for two different edges. This is an ambiguity of the threshold data without a finite profile constraint. It makes no assertion that both profiles solve the same prescribed bulk boundary problem.

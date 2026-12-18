# What can a measurement of the outgoing source resolve?

Changing the donor half-splitting from zero to $h$ removes a threshold eigenstate. The outgoing source alone can reveal this change if its incident energy and outgoing momentum are resolved finely enough. Here are three different comparisons.

* **Every fixed normalized incident packet** gives outgoing source states whose trace distance tends to zero. This controls every measurement on the source, including measurements of coherence.
* **Uniformly over all packets**, signed momentum measured with additive Gaussian noise of standard deviation $\sigma$ has total variation distance at most
  $$
   h^2(0.845+0.139/\sigma+0.0415/\sigma^2).
   \tag{1}
  $$
  At $h=0.00125$ this is below $0.000672$ for $\sigma=0.01$ and below $0.00264$ for $\sigma=0.005$. These are absolute bounds on the change in the probability of any event.
* **Arbitrarily narrow packets and ideal resolution** preclude a uniform bound tending to zero. The asymptotic momentum scale for the Gaussian detector is $h^2$, as shown below. The finite bound (1) need not be sharp.

## Source state after the internal degrees of freedom are traced out

Use the common cubic model with $J=0.08$, $d=1/8$, $g^2=0.06$, $0\le h\le0.0025$. In the even and odd donor basis $D_+,D_-$ the perturbation is $h(|D_+\rangle\langle D_-|+|D_-\rangle\langle D_+|)$. Write $\nu_h^\pm$ for the spectral laws of $H_h$ at these unit vectors and $\nu_h=\nu_h^-$. The model's upper spectral edge is $u=0.96$ and there is no upper pole. Both donor laws have mean $d$ and variance $g^2+h^2$, by applying $H_h$ once.

The source kinetic operator is $-\partial_x^2$. The vacuum has internal energy zero, the excited sector has energy $1+H_h$ and a point contact of strength 2 connects the vacuum to $D_-$. Let $f(E)$ be a unit incident amplitude from the left in energy normalization, supported in $I=[2.24,2.26]$ and extended by zero elsewhere. Put

$$
 p_E(y)=\sqrt{E-1-y},\qquad
 L_h(E)=\int p_E(y)^{-1}\,d\nu_h(y),\qquad
 x_h=L_h/\sqrt E,\qquad t_h=(1+x_h)^{-1}.
$$

All excited modes are open. In the free source kinetic energy coordinate $s>0$, with right and left amplitudes as two components, define

$$
 a_h(s)=f(s)(t_h(s),t_h(s)-1),\qquad
 b_h(E)=E^{-1/4}t_h(E)f(E),\qquad
 w_{h,y}(s)=-i(1,1)s^{-1/4} b_h(s+1+y).
$$

Products containing $f$ are zero outside its support. The reduced state is

$$
 \rho_h=|a_h\rangle\langle a_h|
 +\int |w_{h,y}\rangle\langle w_{h,y}|\,d\nu_h(y).
 \tag{2}
$$

Indeed continuity and the derivative jump at zero give the same outgoing excited amplitude $-it_h/p_E(y)$ on both sides for unit unscaled incidence. Multiplication by $\sqrt{p_E(y)/\sqrt E}$ converts it to flux normalization. At fixed $y$, changing variables from $E$ to $s=E-1-y$ preserves Lebesgue measure. Tracing the internal spectral coordinate gives (2). This retains coherence between different source energies within each vector and between the two directions. At energy $E$ the excited probability is $P_h=2x_h/(1+x_h)^2$.

## Exact second-order comparison

For any twice continuously differentiable function $F$ on the common spectral interval, including a trace-class-valued function,

$$
 \int F\,d(\nu_h-\nu_0)
 = h^2\iiint F[x,y,z]\,d\nu_0(x)\,d\nu_h^+(y)\,d\nu_0(z).
 \tag{3}
$$

Here $F[x,y,z]$ is the second divided difference. Equivalently it is the integral of $F''((1-r-s)x+ry+sz)$ over $r,s\ge0$, $r+s\le1$, with area $1/2$. This follows by two applications of the fundamental theorem of calculus.

To prove (3), set $R_h=(\zeta-H_h)^{-1}$ and write $hB=H_h-H_0$. Expand exactly as
$$
 R_h=R_0+hR_0BR_0+h^2R_0 B R_h B R_0 .
$$
At $D_-$ the linear term vanishes by parity. The quadratic term is a product of two odd unperturbed resolvent entries and one even perturbed entry. This proves (3) for $F(v)=(\zeta-v)^{-1}$ since its second divided difference is the product of the three scalar resolvents. Expanding at infinity proves it for polynomials. Approximate $F''$ uniformly by polynomials and integrate twice to conclude. In particular every convex scalar response increases or stays unchanged.

For $j=1,3,4,5$ the following bounds hold for either donor law, uniformly on $I$.

$$
 \int p_E(v)^{-j}\,d\nu_h^\pm(v)\le C_j,
 \qquad (C_1,C_3,C_4,C_5)=(1,1.28,1.73,2.65).
$$

To check them use $G(v)=(1.24-v)^{-j/2}$. Its second derivative increases, so $G[d,d,v]\le G[d,d,u]$. The expectation is at most
$$
 G(d)+(0.06+0.0025^2)\,
 \frac{G(u)-G(d)-(u-d)G'(d)}{(u-d)^2}.
$$
By convexity these bounds apply also at any convex combination of the three arguments in (3). Jensen's inequality supplies $L_h\ge(2.26-1-d)^{-1/2}>0.938$. Equation (3) gives $0\le L_h-L_0\le3h^2 C_5/8<h^2$ for $h>0$. Hence
$$
 0.623<x_h<0.669,\qquad
 0\le t_0-t_h\le0.254h^2,\qquad
 0\le P_h-P_0\le0.12h^2 .
$$

## Signed momentum with Gaussian resolution

For a detector event let $G(p)$ be its probability after adding a centered Gaussian of standard deviation $\sigma$ to a momentum chosen equally from $p,-p$. The derivatives of the Gaussian density integrate to zero. Their half absolute integrals give
$$
 0\le G\le1,\qquad |G'|\le0.4/\sigma,\qquad
 |G''|\le0.484/\sigma^2 .
$$

At fixed $E$ the excited conditional event probability is $Q_h=\int p^{-1}G(p)\,d\nu_h/L_h$ with $p=p_E(v)$. Apply (3) to $F(v)=p^{-1}(G(p)-Q_0)$. Its second derivative is

$$
 \tfrac34 p^{-5}(G-Q_0)-\tfrac34 p^{-4}G'+\tfrac14 p^{-3}G''.
$$

Consequently the conditional total variation distance at fixed incident energy is at most
$$
 |Q_h-Q_0|_{\rm sup}\le
 h^2(1.06+0.277/\sigma+0.083/\sigma^2).
 \tag{4}
$$
For the full packet conditioned on excitation add $0.256h^2$ to (4) to allow for reweighting the incident density by $P_h$. Indeed the unnormalized weights increase by at most $0.12h^2$ in total and their original mass exceeds $0.47$.

At fixed $E$ the elastic transmission weight $t_h^2$ decreases, while elastic reflection and excitation weights increase. Their three-outcome total variation distance is $t_0^2-t_h^2\le0.314h^2$. Add (4) multiplied by $P_h\le1/2$ and round upward to obtain (1). A momentum detector is diagonal in the source momentum, so integrating against $|f(E)|^2$ cannot increase this bound. The incident phase is unrestricted.

## All source measurements

Use $D(\rho,\tau)=\tfrac12\|\rho-\tau\|_1$, the largest possible event probability difference over all source measurements. If the zero extension of $f$ belongs to $H^2(\mathbb R)$, then

$$
 D(\rho_h,\rho_0)\le h^2
 \left(0.47+\|b_0\|_2\|b_0''\|_2+\|b_0'\|_2^2\right).
 \tag{5}
$$

First replace $t_h$ by $t_0$ while keeping the same internal law $\nu_h$. In the direct sum of the vacuum and excited spaces the vector difference has squared norm
$$
 2\int_I |f|^2(1+x_h)|t_h-t_0|^2\,dE\le(0.465h^2)^2 .
$$
One vector is normalized, so half the trace norm of the difference of the two outer products is at most $0.465h^2(1+0.465h^2/2)<0.47h^2$ for $h>0$. Partial trace contracts this norm.

It remains to apply (3) to $F(y)=|w_{0,y}\rangle\langle w_{0,y}|$. Translation in $L^2$ gives two continuous derivatives for this packet. For $j\le2$,
$$
 \|\partial_y^j w_{0,y}\|_2^2
 \le2p_{2.24}(y)^{-1}\|b_0^{(j)}\|_2^2 .
$$
The trace norm of $F''$ is bounded by $2\|w\|\|w''\|+2\|w'\|^2$. Now use $C_1=1$, the simplex area $1/2$ and the factor $1/2$ in trace distance. This gives (5).

For example take $f$ proportional to $\cos^2(\pi(E-2.25)/B)$ on $I$ with $B=0.02$. Its normalized derivative norms are $2\pi/(\sqrt3 B)$ and $4\pi^2/(\sqrt3 B^2)$. The suprema of $E^{-1/4}t_0$ and its first two derivatives are bounded by $0.51,0.24,0.72$, respectively, by differentiation using $|L_0'|\le C_3/2$ and $|L_0''|\le3C_5/4$. Equation (5) gives **trace distance below 0.037** at $h=0.00125$.

For any fixed unit $L^2$ amplitude, approximate in norm by smooth normalized packets. The outgoing joint map is isometric for every $h$, and partial trace contracts trace distance. The two approximation errors are bounded by twice the input norm error, independently of $h$. Thus every fixed packet has vanishing trace distance, including a flat density with any fixed phase.

## Where the uniform conclusion ends

At exact matching the odd law has an atom of weight $Z$ at zero. For every fixed $h>0$ it has no such atom. A packet concentrated within $\epsilon$ of $E_*=2.25$ and a sharp outgoing kinetic-energy test within $\epsilon$ of $E_*-1$ detect the atom. At positive splitting the test needs $|y|\le2\epsilon$ and its probability vanishes as $\epsilon\downarrow0$. At zero splitting it tends to
$$
 M(E_*)=\frac{2Zt_0(E_*)^2}{\sqrt{E_*}\sqrt{E_*-1}}>0 .
$$
Thus unrestricted source measurements do not become uniformly insensitive over all preparations.

A sharper asymptotic statement uses the common model's threshold density result. Only this last argument needs its resonance scaling. In total variation the odd law at $h>0$ equals the old continuous part plus a peak of mass $Z$ distributed as $Y_h=\alpha h^2+h^3U$, up to $o(1)$. Here $U$ has a fixed centered Cauchy law, $Z=(1+dW_0/0.48)^{-1}$, $\alpha=Z/[2d(W_0-1)]$ and $W_0$ is the cubic Watson integral. Equivalently $Z\simeq0.717$ and $\alpha\simeq5.55$. The disappearing negative-pole weight is included in the error. One may discard $|Y_h|>0.1$ with $o(1)$ loss.

In fact
$$
 \lim_{h\downarrow0}\sup_{\|f\|_2=1}D(\rho_h,\rho_0)
 =\max_{E\in I} M(E)
$$
where $M(E)$ is the formula above with $E$ in place of $E_*$. For the lower bound center the sharp test at any interior energy and use continuity. For the upper bound replace $t_h$ by $t_0$ as in (5). The old continuum cancels and the residual law error costs $o(1)$ uniformly since the vector norms are bounded. The remaining two positive peak contributions each have trace $\int |f(E)|^2M(E)\,dE+o(1)$ uniformly, by continuity of $p_E(y)^{-1}$ near $y=0$. Half the norm of their difference is bounded by half the sum of their traces.

The same law relates the two experimental resolutions to the splitting.

* For **all source measurements**, a family of zero-extended $H^1$ amplitudes with $h^2\|f_h'\|_2\to0$ suffices. After replacing $t_h$ by $t_0$ the old continuous part cancels in (2). The law error costs $o(1)$ uniformly because the vectors are bounded. On each fixed bounded set of $U$, the shift of $b_0$ costs at most $|Y_h|\|b_0'\|_2=o(1)$, and $s^{-1/4}$ is uniformly bounded on the shifted support. Truncating $U$ and then sending the truncation to infinity proves convergence.
* For **Gaussian momentum observations**, uniform convergence over packets holds exactly when $\sigma/h^2\to\infty$. The peak's weight changes by $o(1)$ uniformly in $E$. On bounded sets of $U$, the two momentum centers shift in magnitude by $\alpha h^2/(2\sqrt{E-1})+o(h^2)$. The total variation distance of equal-width Gaussians is bounded by the center shift divided by $\sqrt{2\pi}\sigma$. This proves sufficiency by truncation. Conversely take a subsequence with $\sigma/h^2\to c<\infty$ and packets supported within $o(h^2)$ of $E_*$. Test if the absolute observed momentum is below $\sqrt{E_*-1}-\alpha h^2/(4\sqrt{E_*-1})$. The old continuous and elastic contributions cancel up to $o(1)$. The event probability difference tends to
  $$
   M(E_*)\left[2\Phi\left(\frac{\alpha}{4c\sqrt{E_*-1}}\right)-1\right]>0,
  $$
  with $\Phi$ the standard normal distribution function and the bracket interpreted as one for $c=0$. Both signs give this same limit because the centers stay away from zero.

The detector resolves the displacement at order $h^2$ before it resolves the smaller intrinsic width at order $h^3$. These conclusions concern one outgoing source with all internal states traced out. They give no bound on a joint measurement of the source and the internal system.

Run `python3 -I -B resolution.py` for the [rational checks](resolution.py) of the finite constants. The asymptotic density result is a separate analytical input.

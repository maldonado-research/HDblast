# What reaches the receiver at the start of the pulse?

[Pressure-matched oblique particles](oblique.md) · [Coefficient check](onset.py) · [Two-shell gravity](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md) · [SUPPLY evolution](../HDBLAST_SUPPLY_20261230/bulk.py)

**An empty receiver initially reflects nearly all the wave power.** That makes the net flux a poor estimate of the incident power. Combining the net flux with normal pressure gives a different test. After removing the area and clock factors, the ratio below starts at one and decreases at about 2.272 per unit emitter proper time for source B. Pure outward radial null dust gives exactly one until the first return to the emitter, even with reflection at the receiver.

## What is compared

Use the [SUPPLY conventions](../HDBLAST_SUPPLY_20261230/checks.md). The coordinate $u$ is emitter proper age and also labels outgoing radial light rays. Receiver proper time satisfies $d\tau=C\,du$. Compare one gap, with emitter radius $s$, receiver radius $R$, emitter energy flux $J_s>0$ into the gap, and receiver net flux $j$ out of it. Let $P_s$ and $P$ be the one-sided normal pressures in the two moving frames. Define

$$
 L=s^3J_s,\qquad
 \mathcal T=\frac{C^2 R^3(P+j)}{2L}.
$$

Take the right limit where the denominator vanishes at launch. This ratio requires the clock relation as well as the two local stresses. It is a diagnostic of propagation and preparation. It is not a probability or a globally conserved energy fraction.

For any nonnegative **radial massless** streams, $(P+j)/2$ is exactly the outward intensity at the receiver. In the gap $ds^2=-aH\,du^2-2a\,du\,dr+r^2d\Omega_3^2$, the outward null geodesic covector is $-du$. Its current conservation gives outward stress $L_+(u)\,du^2/r^3$ even in the presence of separately conserved ingoing matter. Thus $C^2R^3(P+j)/2=L_+$. Before any return reaches the emitter $L_+=L$ for radial emission. Later a net flux at the emitter would have to be replaced by the outward contribution for that identity.

## The emitter

Assume a regular one-sided launch from vacuum scalar data with bounded metric derivatives, no trapping, finite nonzero gap and smooth material data on the first clock segment. Use

$$
 e=s(0)=1.8,\quad R_0=2,\quad m_0=8,\quad y=s',\quad y(0)=0,
 \quad A=\sqrt{1+s^2+y^2},\quad b=A-2s\Sigma .
$$

Here $\Sigma$ and $p_e$ are emitter density and pressure. The initial exterior has $h_0=1+r^2-m_0/r^2$, $b_0=\sqrt{h_0(e)}$, $a_0=1/b_0$ and $H_0=h_0/b_0$. Write $\Phi$ for the round scalar amplitudes, $\Lambda=\mathrm{diag}(63,63,35,35)$, $q=\partial_r\Phi$ at fixed $u$, $W=\Phi(u,s)$, $U=(b+y)q_s$ and $v=W'=F+U$. For [the fitted material](../HDBLAST_AUTONOMOUS_SOURCE_20261228/material.md) with [zero initial displacement slope](../HDBLAST_SURFACE_FIELD_20261228/surface.py), $F=f u+O(u^2)$ with $f\ne0$. The leading force is the initial clock speed times the derivative of the two force columns, distributed between the two multiplets with the initial mixing angle. The spring contributes only at higher order. Put $\bar\lambda=f^\top\Lambda f/|f|^2$.

The exact emitter identities are

$$
 J_s=v\cdot F,\qquad
 P_s-J_s=\frac12\left(|U|^2-W^\top\Lambda W/s^2\right).
$$

Set $Y=r^{3/2}\Phi$. The bulk wave equation gives

$$
 \partial_r(2Y_u-HY_r)=-\mathcal U Y,\qquad
 \mathcal U=\frac{3H_r}{2r}+\frac{3H}{4r^2}+\frac{a\Lambda}{r^2}.
$$

Before a reflected characteristic can reach the emitter, $Y_r$ there is $O(u^3)$. Indeed, along $dr/du=-H/2$ its source is $(H_rY_r-\mathcal UY)/2$. Integrating from zero data gives $Y_r=O(u\sup|Y|)$ in the near-source wedge. The radial integral and $W'=F+U$ then give $W=O(u^2)$ and $Y=O(u^2)$ there. Hence

$$
 W=f u^2/2+O(u^3),\qquad U=-3b_0 W/(2e)+O(u^3),
$$

$$
 J_s=|f|^2u^2+O(u^3),\qquad
 \frac{P_s}{J_s}=1-\alpha u^2+O(u^3),\qquad
 \alpha=\frac{\bar\lambda-9b_0^2/4}{8e^2}.
$$

The pressure deficit is positive for both SUPPLY eigenvalues. No nonnegative radial null streams can match it, since they have $P_s\ge|J_s|$. A radial comparison at fixed power therefore changes the source recoil. The junction term $-A P_s/\Sigma$ in $y'=A[(3bp_e/s-P_s)/\Sigma-2\Sigma]-s$ makes the change explicit. The threshold $9b_0^2/4\simeq3.9844$ also explains why the low eigenvalues 0 and 3 give the opposite pressure sign to 8 in the [earlier fixed-source ramp](https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_FIRST_RECOIL_20261227/nonlinear). This threshold concerns onset only.

## Propagation and the receiver

Write $\phi=\Phi(u,R)$ and $v_{\rm wall}=d\phi/d\tau$. The [surface equation](../HDBLAST_SURFACE_FIELD_20261228/action.md) starts with $\phi=v_{\rm wall}=0$ and $dv_{\rm wall}/d\tau=(S-v_{\rm wall})/Z-3kv_{\rm wall}-(\mu^2+\Lambda/R^2)\phi$ to leading orders, where $Z=0.05$, $k=d\log R/d\tau$, $\sigma=9/8+\rho$ and $C=a_R R(\sigma+k)$. The loading force is higher order and the threshold drive is initially off. The incoming characteristic is $S=(2\Phi_u-Hq)_R/C$. Integrating the bulk equation exactly gives

$$
 C R^{3/2} S=s^{3/2}(2v-U)-\tfrac32 H_s\sqrt s\,W
 +\tfrac32 H_R\sqrt R\,\phi-\int_s^R\mathcal UY\,dr .
$$

The reflected layer must be retained in estimating the errors. On a regular short interval $S=O(u)$, $v_{\rm wall}=O(u^2)$ and $\phi=O(u^3)$. To see the orders, the boundary value $q_R=(2v_{\rm wall}-S)/[R(\sigma+k)]$ drives $Y_r$ only across a strip of width $O(u)$ along ingoing rays. With bounded coefficients the radial integral bounds $\sup|Y|$ by a constant times $u^2+u\sup|S|+u\sup|Y|$. The integrated equation above bounds $\sup|S|$ by a constant times $u+\sup|Y|+u^2\sup|S|$. Absorb the small terms for sufficiently short times. Away from that strip $Y=e^{3/2}f u^2/2+O(u^3)$, while throughout the strip $Y=O(u^2)$. Its effect on the potential integral beyond the leading expression is therefore $O(u^3)$. Extending the near-source estimate for $q$ to the receiver itself would be incorrect.

With $c=2(e/R_0)^{3/2} f/C_0$ this gives $S=c u+O(u^2)$ and $v_{\rm wall}=C_0 c u^2/(2Z)+O(u^3)$. Thus

$$
 j=v_{\rm wall}\cdot(S-v_{\rm wall})=\frac{C_0|c|^2}{2Z}u^3+O(u^4),\qquad
 P=\frac{|c|^2}2 u^2+O(u^3).
$$

For a radial particle interpretation the required fractional absorption $2j/(P+j)$ begins as $2C_0 u/Z+O(u^2)$. No fixed reflected fraction fits that rise. This Taylor coefficient cannot be extrapolated to a finite absorption law.

Finally $2(P+j)=|S|^2-\phi^\top\Lambda\phi/R^2$ and $|2v-U|^2=4J_s+|U|^2$. The unknown next coefficient of the source force cancels in the ratio. Squaring the integrated identity gives

$$
 \mathcal T_{\rm wave}=1-\delta u+O(u^2),\qquad
 \delta=\frac12\left[\frac{3b_0}{2e}+
 \frac1{b_0}\int_e^{R_0}\left(\frac{15}4+
 \frac{\bar\lambda+3/4}{r^2}+\frac{9m_0}{4r^4}\right)dr\right].
$$

The unperturbed metric enters this coefficient because the potential multiplies a field of order $u^2$. The derivation allows the coupled metric and both walls to evolve. It assumes the indicated regular solution exists and gives no numerical radius of validity.

## Reproduction

Run **python3 -IB onset.py** with the sibling studies present. The optional argument is a path to [material.csv](../HDBLAST_AUTONOMOUS_SOURCE_20261228/material.csv). The check uses rational algebra, a decimal spline calculation and a separate fixed-metric geodesic control. For source B, the $10^{-12}$ initial mixing angle changes $\bar\lambda$ from 63 by less than $3\times10^{-23}$. With the main unseeded receiver, $C_0\simeq2.769997$, $|f|^2\simeq46.88297$. The leading coefficients of $J_s-P_s$, $P$ and $j$ are respectively about 106.745, 8.909 and 493.54. The slope $\delta$ is 2.27174411 for eigenvalue 63 and 1.68727320 for 35. See the [oblique comparison](oblique.md) for a particle source that also fits the emitter pressure to leading nontrivial order.

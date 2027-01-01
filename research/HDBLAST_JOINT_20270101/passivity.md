# How much of one normal pulse can reach the hot line?

[Reciprocal interface](../HDBLAST_RETURNS_20270101/opacity.md) · [Spring and scalar dynamics](../HDBLAST_COUPLING_20270101/response.md) · [Independent check](passivity.py)

**At most 1.98015% of the incident energy reaches the hot line** for $\gamma=10$, $\Gamma=.05$ and equal response times. The bound includes energy still in the hot spring. It holds at every stopping time, even for a strongly nonlinear field. The reason is that only one combination of the two incident waves can drive the field.

## Assumptions and energy budget

Use the reciprocal bulk and hot lines $B,E$ directly at normal incidence, with no circulator or dump. Keep the local line equations in wall proper time. For $g=(\gamma,\Gamma)>0$, input $a=(l,0)$, force $F_j=\sqrt{g_j}\,y_j$, common constant lag $\tau\ge0$ and field velocity $v$, take

$$
 \tau\dot y_j+y_j=2a_j-\sqrt{g_j}\,v,\qquad
 b_j=y_j-a_j,\qquad M_j=\tfrac12\tau y_j^2.
$$

The outputs have powers $b_j^2$. Start both springs relaxed. At zero lag use the algebraic equation and set the spring energies to zero. Allow any real locally square-integrable $l$ for which the dynamics are defined. On $[0,T]$ write $\|f\|^2=\int_0^T f^2dt$, $I=\|l\|^2$. Evaluate stored energies at $T$.

Assume the field starts with no available energy and is passive, so its cumulative received work $K=\int_0^T(F_B+F_E)v\,dt$ is nonnegative at every $T$. For instance, with $v=\dot\phi$, $\dot v=F_B+F_E-U'(\phi)-3Hv$, $U\ge0$, zero initial kinetic and potential energies and any $H\ge0$,

$$
 K=\tfrac12v(T)^2+U(\phi(T))+\int_0^T3Hv^2dt.
$$

This includes $U=.039\tanh^2(\phi/.03)$. Each line satisfies $\dot M_j=a_j^2-b_j^2-F_jv$, hence

$$
 I=\|b_B\|^2+\|b_E\|^2+M_B+M_E+K .
$$

## A second balance isolates the hot output

Set $G=\gamma+\Gamma$, $c=\sqrt{\gamma/G}$ and $s=\sqrt{\Gamma/G}$. For any pair $x$ use the orthogonal combinations $x_+=c x_B+s x_E$ and $x_-=s x_B-c x_E$. The bright combination carries all the force, $F_B+F_E=\sqrt G\,y_+$. The dark one is independent of the field,

$$
 \tau\dot y_++y_+=2c l-\sqrt G\,v,\qquad
 \tau\dot y_-+y_-=2s l .
$$

The dark output has transfer function $(1-\tau p)/(1+\tau p)$ from $a_-$ in Laplace variable $p$. Its modulus is one on the imaginary axis. At finite time some energy can still be in its spring. Multiplying each equation by its own $y_\pm$ and integrating gives

$$
 \|b_+\|^2+\tfrac12\tau y_+^2+K=c^2 I,\qquad
 \|b_-\|^2+\tfrac12\tau y_-^2=s^2 I.
$$

Multiply the first balance by $2s^2$ and the second by $2c^2$. Since $x_E=sx_+-cx_-$, the sum of the two squares $x_E^2+(sx_++cx_-)^2$ is $2s^2x_+^2+2c^2x_-^2$. Thus

$$
 \boxed{\|b_E\|^2+M_E+2s^2 K+
 \|s b_++c b_-\|^2+\tfrac12\tau(s y_++c y_-)^2
 =\frac{4\gamma\Gamma}{(\gamma+\Gamma)^2}I.}
$$

Every term on the left is nonnegative. For a finite-energy input, dropping the last four terms and taking $T\to\infty$ bounds the entire hot output, even if the field never fully relaxes. The bulk spring and field can still hold substantial energy when driving ends. One cannot infer that the rest has already reflected.

## Sharpness and scope

For a linear field of mass squared $m^2=260/3$ at $H=0$, the [normal transmission formula](../HDBLAST_RETURNS_20270101/opacity.md) reaches $800/40401$ at the positive root of

$$
 m^2-\omega^2+\frac{G\tau\omega^2}{1+\tau^2\omega^2}=0 .
$$

At $\tau=.00343$ this gives $\omega\simeq9.47404$. The bright characteristic polynomial is $\tau p^3+p^2+(G+\tau m^2)p+m^2$. For $\tau>0$ the cubic stability test reduces to $G+\tau m^2>\tau m^2$. At zero lag the quadratic is stable too. Hence a long truncated sinusoid from rest approaches that fraction as the initial transient becomes negligible. This proves sharpness over the allowed class.

The hot output counts as heat if it thermalizes. The integrals use local powers without expansion weights. The bound allows Hubble damping under the stated line equations. It gives no bound on the fraction of later comoving radiation retained. Thermal input, unequal lags, oblique propagation and additional energy sources require separate analysis. If a reflected pulse is sent back, $I$ must use the full incident signal at the port.

Run `python3 -IB passivity.py` with NumPy and SciPy. The check verifies the differentiated identity as an exact quadratic in the physical forces, drive and velocity at the stated couplings. It also solves the linear harmonic equations and integrates six nonlinear pulses, testing both balances at every accepted step. Those numerical tests illustrate the identity. The proof covers all times.

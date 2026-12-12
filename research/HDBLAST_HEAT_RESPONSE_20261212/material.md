# How much heat can form while the pulse is arriving?

An intermediate state can store energy and give some back to the scalar. Only the part it passes to radiation contributes to the modeled heat. A finite response time limits both transfers over a short interval, even when the response to steady motion has the same strength as before.

## One extra state on the receiving shell

The [pressure calculation](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7377d2ee166741770a973c25098d5c14d5720b13/checkpoint_2026_12_12/material/HEAT.md) in the Unified Theory of Everything project shows why an instantaneous heating term needs a physical explanation. In its restricted class of outgoing wave baths, exact constant frictional heating for arbitrary rates requires an endpoint pressure response. The [finite response study](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7377d2ee166741770a973c25098d5c14d5720b13/checkpoint_2026_12_12/compression/RESPONSE.md) separately uses three variables to retain scalar and compression effects at low frequency. We borrow the quadratic storage and radiation dilution for just **one scalar input**. We omit the compression coupling and use a constant relaxation rate. No result on spatial stability or characteristic speeds carries over automatically.

Use receiver proper time, radius $a>0$, $H=\dot a/a$ and scalar speed $u=\dot\phi$. Let $x$ store density $x^2/2$, and $r$ denote radiation **excluding** that storage. Both have pressure one third of their density by assumption. Including the scalar and excluding shell tension gives

$$
e=V+\tfrac12 u^2+\tfrac12 x^2+r,\qquad
p=-V+\tfrac12 u^2+\tfrac13(\tfrac12 x^2+r).
$$

Take $\lambda>0$, $g=\sqrt{\gamma\lambda}$, $\gamma=1$ in model units. In the [earlier wave coupling](https://github.com/maldonado-research/HDblast/blob/4344c650150e3ca2e19ca4e362d492666f61ad86/research/HDBLAST_AUTONOMOUS_SWITCH_20261212/switch.py#L165-L186) let $j$ be the signed incident amplitude and $b$ the field-dependent coupling. The modified equations are

$$
\dot u=-3Hu-V' + 2bj-b^2u-gx,\qquad
\dot x=gu-(\lambda+2H)x,\qquad
\dot r=\lambda x^2-4Hr .
$$

The $2H$ term makes the stored density redshift as $a^{-4}$ without exchange. Multiplying the first two equations by $u,x$ and adding the radiation and potential derivatives gives

$$
\dot e+3H(e+p)=j^2-(j-bu)^2 .
$$

Both the intermediate exchange $gxu$ and heat production $\lambda x^2$ cancel internally. With $j=0$, the shell still loses power $b^2u^2$ to the bulk. The coefficient $\gamma$ is the steady damping at $H=0$. For constant $H$ with $\lambda+2H>0$, steady $u$ instead gives $gx=\gamma\lambda u/(\lambda+2H)$ after transients. A constant zero-frequency response at rest does not fix the response in expansion.

## Exact bounds for a finite interval

On any receiver interval $[0,T]$ beginning with $x(0)=0$, set $U=a^2u$, $X=a^2x$, $R=a^4r$. The expansion terms drop out.

$$
\dot X=gU-\lambda X,\qquad
X(t)=g\int_0^t e^{-\lambda(t-s)}U(s)\,ds,\qquad
\dot R=\lambda X^2 .
$$

Write $B=\gamma\int_0^T U^2\,dt$ for the instantaneous law evaluated on the **same** $a,u$ history. The weighted work taken from the scalar is $W=\int_0^T gUX\,dt=\Delta R+X(T)^2/2$. Squaring $\dot X+\lambda X=gU$ and integrating gives

$$
B=\Delta R+X(T)^2+\lambda^{-1}\int_0^T \dot X^2\,dt .
$$

These quantities use the radiation weight $a^4$, distinct from work per comoving volume with weight $a^3$. For $d=\lambda T$ the following inequalities hold even if $u$ changes sign.

* **Total transfer.** Symmetrizing the integral for $W/\gamma$ gives the kernel $(\lambda/2)e^{-\lambda|t-s|}$. Using $2U(t)U(s)\le U(t)^2+U(s)^2$ bounds the integral by the largest row integral times $\int U^2$. The maximum occurs at $t=T/2$, so $W\le(1-e^{-d/2})B$.
* **Heat.** For $B>0$ the sharp unrestricted bound is
  $$
  \frac{\Delta R}{B}\le\frac{d^2}{d^2+z^2}
  <\frac{d^2}{d^2+\pi^2/4},\qquad z\cot z=-d,\quad \pi/2<z<\pi .
  $$
  Indeed the minimum of $(\int\dot X^2+\lambda X(T)^2)/\int X^2$ at $X(0)=0$ is the lowest eigenvalue of $-\partial_t^2$ with $\dot X(T)+\lambda X(T)=0$. The quadratic form is positive. The lowest sine solution gives eigenvalue $z^2/T^2$. Substituting into the identity for $B$ gives the bound. Equality in the first inequality is attained with $X\propto\sin(zt/T)$ and $U=(\dot X+\lambda X)/g$ if $U$ is freely chosen.

Thus for $d\ll1$ the maximum weighted heat fraction is of order $d^2$, whereas the total transfer fraction is at most $d/2$. The actual scalar speed responds to the new force. **These estimates cannot compare two separately evolved trajectories by holding only the launch fixed.**

## What counts as heat?

For $r(0)\ge0$ the equations preserve $r\ge0$ and $R$ is nondecreasing. The power $gxu$ can have either sign. If radiation is locally equilibrated, has zero chemical potentials and fixed degrees of freedom, the first law gives $T_{\rm rad}\,d(a^3s_{\rm rad})/dt=a^3\lambda x^2$ for temperature $T_{\rm rad}>0$ and entropy density $s_{\rm rad}$. Equivalently $a^3s_{\rm rad}\propto R^{3/4}$ in that regime. No thermal entropy is assigned to $x$. Without those assumptions the equations establish a nonnegative transfer to a radiation fluid. They supply no collision rate, particle distribution, temperature measurement or microscopic action for this response.

## Check during illumination

Run the following command in the study directory with the same inputs as [the pulse calculation](pulse.py).

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B kernel.py
~~~

[This check](kernel.py) reconstructs $X$ and $\Delta R$ by integrating the exponential kernel on 2,048-step receiver histories. It uses the radius and scalar speed from the same coupled solver and compares against the terminal state. Time runs from first contact to the comparison cut, including the brief interval after the switch closes. The largest relative difference for terminal $x,r$ in these six cases was below $3.0\times10^{-9}$. This tests the heat calculation conditional on the sampled scalar histories.

| Source mixture | Rate | $\Delta R/B$ | Sharp upper limit, rounded up | $W/B$ |
|---:|---:|---:|---:|---:|
| 0 | 0.01 | 4.474e−9 | 4.757e−9 | 4.654e−5 |
| 1 | 0.01 | 4.586e−9 | 4.848e−9 | 4.696e−5 |
| 0 | 0.3 | 4.016e−6 | 4.270e−6 | 0.001395 |
| 1 | 0.3 | 4.117e−6 | 4.352e−6 | 0.001407 |
| 0 | 10 | 0.004113 | 0.004362 | 0.04509 |
| 1 | 10 | 0.004212 | 0.004441 | 0.04548 |

For the fastest finite response tested, the sharp bound limits the fraction to less than 0.45% in both pulses. The numerical heat is already above 94% of that ceiling in each case. The denominator is the instantaneous heat on the same trajectory. These percentages concern the early interval only.

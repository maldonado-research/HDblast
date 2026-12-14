# Can a slower pulse still push the scalar over the barrier?

**For these two inputs, any uniform stretch from 2 through 30 at fixed integrated incident power prevents crossing before the first channel echo.** The energy offered by the incident pulse is unchanged. The fraction returned through the scalar port increases enough to make the climb impossible.

Use the [original shell and channel equations](../HDBLAST_SHELL_SPECTRUM_20261214/afterturn.md) and the [optional radiation fluid](../HDBLAST_SHELL_SPECTRUM_20261214/dynamic.md). The channel round trip is 2 in its conformal clock $d\tau=dt/\alpha$, with $\alpha=a/a_0$, and it has no prehistory. The initial scalar and both radiation densities vanish. The two contact records here are 0-16384 and 1-16384. For the analysis set the contact mass by the exact constraint. Use the archived binary64 knots and linear interpolation, then zero immediately beyond the last knot.

## Two competing requirements

For $s>0$ prescribe $j_s(t)=j(t/s)/\sqrt{s}$. Then $\int j_s^2dt=\int j^2dt$ and the [frequency fraction](inventory.md) becomes $f_s(W)=f(sW)$. Retaining 90% of the squared norm at a trial cutoff $W=900$ requires $s\gtrsim4.19$ and $s\gtrsim3.93$ on the two pulses. In contrast, *no* stretch in $[2,30]$ supplies a first-flight crossing, even allowing continuous choices between the simulated points.

This holds only for the prescribed pulses, port, barrier and delay law. A new pulse shape, different coupling or later feedback could change the result. Stretching the drive specifies new boundary data. Whether a full bulk solution can supply those data remains open.

## Loss before the first possible crossing

Write $U=u^2/2+V(\phi)$ for scalar energy, $P=.01272$ for barrier height and $b$ for the port. Before any visit to the crest $\phi=D=.0012$, the extra damping is identically zero. Before the first echo, $h=\alpha^{-3}u$. With $F=j_s^2$ and $B=(j_s-bu)^2$ the scalar law gives

$$
 \dot U=F-B-\lambda u^2,\qquad \lambda=\alpha^{-3}+3H.
$$

The next section checks $\lambda>0$ up to the first possible event $U=P$. Under this sign, $U(t)\le E(t/s)$ with $E(v)=\int_0^v j^2\,dt$. Let $T$ be the first **unstretched** knot at or after .00123. The [prefix check](stretch_bounds.csv) gives $.0125<E(T)<P$, $T<.001231$ and $X=\int_0^T\sqrt{2E(v)}\,dv<.000134$. Thus $U=P$ cannot occur before $sT$, and $\phi(sT)\le sX$.

Define $A(p)=\int_0^p b(q)dq$ and $J=\int_0^T j\,dt$. Integration of the returning amplitude gives the following identity and Cauchy bound.

$$
 \int_0^{sT}(j_s-bu)dt=\sqrt{s}\,J-A(\phi(sT)),\qquad
 \int_0^{sT} Bdt\ge \frac1T\left[J-\frac{A(\phi(sT))}{\sqrt{s}}\right]^2.
$$

For $s\ge2$, $A(\phi(sT))/\sqrt{s}\le A(.000134s)/\sqrt{s}<.002970$. To check this last inequality, $b$ is positive and decreasing on the positive axis. At $p=.000268$, $A(p)<.00420$ by an upper rectangle sum with width $4\times10^{-8}$ and $A(p)>2pb(p)$ since $b(.000069)>20$ and $b(.000268)<2$. Beyond this point the explicit port has $-p b'(p)/b(p)>1/2$, so $A(p)-2pb(p)$ increases and $A(p)/\sqrt p$ decreases. This argument also covers negative $\phi(sT)$ since $A$ is increasing.

| Input | Lower $J$ | Upper $E(\infty)$ | Upper energy spare above $P$ | Lower returned energy by $sT$ |
|---|---:|---:|---:|---:|
| 0 | .003659 | .013069 | .000349 | .000385 |
| 1 | .003712 | .013122 | .000402 | .000447 |

The return alone consumes more than the spare energy. Therefore $U=P$ cannot be reached any time from $sT$ through first echo, including the part of the drive after $sT$. All required input inequalities use exact rational arithmetic on decoded knots, including upper sums for $X$ with upward rounding of square roots. The port sum checks upper bounds by taking tenth powers.

## Checking the sign of scalar damping

Take $2\le s\le30$ and work up to the first of $U=P$, $\tau=2$, or a failure of the temporary bounds

$$
 H<0,\qquad \alpha>.7,\qquad x=-\alpha^3 H<.2,\qquad M>0 .
$$

They hold at contact. While they hold, $\alpha\le1$, $t\le2$, and $\lambda=(1-3x)/\alpha^3>.4$. Write $z=e-V=u^2/2+r$, with $r$ the channel density. The constraint and nonnegative mass give $2e\le H^2+a^{-2}<.433$, so $e<.25$.

1. The exact reduced acceleration law is $\dot H=-a^{-2}-2H^2+4V+2V^2-2z^2-(1+e)u^2-F-B$. Since $0\le V\le U\le P$ and $a\le a_0<4.7001$, this gives $\dot H<.006-F$. Up to $t=.00024s$, $H(0)<-.000045$ suffices. Between $.00024s$ and $sT$, $E(.00024)>.00025>.006(30)(.001231)$. Later $E(T)>.0125>.006(2)$. Integrating in each case from contact proves strict negativity.
2. From $H<0$ and $a\le a_0$, the mass law gives $M\ge M(0)-2a_0^4(1.25) E(\infty)>6$ since $a_0>4.6999$, $M(0)\ge a_0^2$ and $E(\infty)<.01313$.
3. Differentiate $x$ and use $2z^2-H^2\le (H^2+a^{-2})^2/2-H^2\le a^{-4}/2$. The second inequality follows since $H^2+a^{-2}<1$. Hence
$$
 \dot x \le 1/a_0^2+1/(2\alpha a_0^4)+1.25u^2+F+B
 <.0468+1.25u^2+F+B .
$$
The integrated scalar law gives $\int(B+.4u^2)dt\le E(\infty)$. Therefore $x<.000046+.0468t+4.125(.01313)<.15$. Finally $(\alpha^3)^{\cdot}=-3x$ and the same linear bound in $t$ yield $\alpha^3>.393>.7^3$ at all $t\le2$.

These strict improvements close the bounds by continuity. The regular state stays bounded on this interval. Since the stretched drive ends by $t=.1842$ and $\tau\le t/.7$, it finishes before any echo. The previous loss estimate now rules out the first scalar energy event before the channel returns.

## Numerical comparison

[The independent trajectory test](stretch.py) uses the archived contact mass, knot-aligned RK4 with substeps of at most $2\times10^{-5}$ and a second pass with half the step limit on each segment. It includes the original port, acceleration and mass equations, the full potential with $m=.02$, and the smoothly activated drag and fluid. After cutoff a DOP853 solve continues to the first echo. It checks the energy, gravity and channel balances. Times are proper model units from contact. In [the table](stretch.csv) zero in the crest column indicates no first-flight crossing.

At $s=1$ the scalar crosses after cutoff in both inputs. The four values $g=.01,.03,.1,.3$ only affect the evolution after crossing. For stretches $2,3,4,5,8,10,20,30$ the table uses $g=.03$, since all four laws coincide until a crossing. The exclusion on the full continuous interval follows from the energy argument independently of numerical trajectory errors.

Run with assertions enabled from this directory using the same environment as the shell calculation.

    python3 -I -B stretch.py

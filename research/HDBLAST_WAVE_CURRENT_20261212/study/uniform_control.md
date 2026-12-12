# One uniform gauge field still falls short with feedback

The uniform control is a bound. It does not require resolving the field's rapid oscillations. For a first climb lasting at most 0.011 model time and receiving integrated incident energy at most 1.5 in the archived units, the uniform energy density stays below **7.32 × 10⁻¹⁹** under the conditions below. The smaller Cloud 5 target is above **7.54 × 10⁻⁸**. Even converting every bit into heat leaves a shortfall greater than **100 billion**. This target is a comparison with a selected initial bath. It is distinct from the small-bias requirement.

The new step is to derive an upper bound on the variation of the rolling field's drive during arrival, allowing the gauge field to react back. The two numerical launches check the input conditions on cold controls only. The theorem applies to any coupled solution meeting the stated conditions. It does not establish that the two launch durations and integrated incident energies stay inside the assumed ranges after changing the receiver.

## Model and assumptions

Use the single uniform SU(2) configuration inside SU(3) from [the archived calculation](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_GAUGE_HEATING_20261212/uniform.md). Let primes denote conformal derivatives, dots proper model time derivatives, $A=au$ and $g^2=4\pi\alpha$. Take $K=1000$ solely to set $B$ as in [vacuum.py](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_GAUGE_HEATING_20261212/vacuum.py), with $\alpha=0.05$. Write

$$
c=\frac{1}{2g^2(M_4L)^2},\quad X=\frac{(q')^2+(q^2-1)^2}{2},
\quad U(q)=q^3/3-q,\quad r=\frac{cX}{a^4}.
$$

Here $5.20\times10^9<B<5.21\times10^9$ and $c<2.1\times10^{-60}$. Use $q_i=1.1$, $q_i'=0$, hence $X_i=0.02205$. For positive orientation and zero drain,

$$
q''+2q(q^2-1)=BA(q^2-1),\qquad X'=BAU',\qquad
\dot u=2bj-b^2u-V'-3Hu-\frac{cB}{a^4}U'.
$$

Here $V'$ means the derivative with respect to the rolling field. The last term removes exactly the work received by the gauge sector since $\dot r+4Hr=cBuU'/a^4$. The proof below also bounds the other orientation with both coupling signs reversed.

Assume the closed-shell equations during arrival, starting on the junction with $4.699\le a_i\le4.701$, $|H_i|\le0.001$ and $\phi_i=u_i=0$. Include the gauge seed in $e_i$ with the corresponding initial junction adjustment. Use the archived port $0<b\le151$ and the uphill potential $V\ge0,\ V'\ge0$. Consider any regular interval starting at first contact with $u\ge0$, $0\le\phi\le0.0012$,

$$
T\le0.011,\qquad W=\int_0^T a^3 j^2\,dt\le1.5.
$$

These conditions allow arbitrary incident waveforms, including ones altered by the return signal. The proof only concerns this first climb in the specified time window.

## Keeping the geometry inside a known range

Set $F=j^2$, $\ell=(j-bu)^2$, $e=V+u^2/2+r$ and $S=3u^2+4r\le6e$. Eliminating the gap mass with the junction gives

$$
\dot e=-HS+F-\ell,\qquad
\dot H=-a^{-2}-2H^2+2e(2+e)-(1+e)S-F-\ell.
$$

Up to a first exit from $4.69\le a\le4.71$, $|H|\le0.05$, $e\le0.015$, the following strict bounds prevent any exit.

- $|a-a_i|\le4.71(0.05)T<0.009$.
- $I=\int Fdt\le1.5/4.69^3$. Thus $e+\int\ell dt\le 10^{-60}+I+6(0.05)(0.015)T<0.01460$.
- Integrating the absolute upper bound on $\dot H$ gives
  $|H|\le0.001+T[4.69^{-2}+2(0.05)^2+4(0.015)+2(0.015)^2+6(1.015)(0.015)]+I+0.01460<0.033$.

The inequalities hold on each prefix. They include flux in both directions.

## Controlling rapid oscillations and closing the bound

Suppose $X$ first reaches $(26B)^4/2$. Until this crossing $r<7.32\times10^{-19}$ and $|U'|=|(q^2-1)q'|\le X$. Consequently the contribution of the gauge force to total variation of $A$ obeys

$$
V_g=\int\frac{cB|U'|}{a^3}dt\le 4.71\,TB\max r<2\times10^{-10}.
$$

Since $A_i=0$ and $A\ge0$, $|A_f|+\mathrm{TV}(A)=2\int(\dot A)_+dt$. On the first climb $\dot A=a(2bj-b^2u-V'-2Hu)-cBU'/a^3$. Discard the two nonpositive terms, use $\int |j|dt\le\sqrt{TI}<0.01265$, and integrate $u$ to get

$$
|A_f|+\mathrm{TV}(A)\le4(4.71)\,[151(0.01265)+0.05(0.0012)]+2V_g<36 .
$$

Apply the archived first-crossing argument with $\widehat B=26B$ and $\widehat A=A/26$. Their product is unchanged and $36/26<1.48$. Specifically $|q|\le\sqrt{1+\widehat B^2}<1.0001\widehat B$. Integration by parts in $X'=\widehat B\widehat A U'$ then gives

$$
\frac{X}{\widehat B^4}\le \widehat B^{-4}
 +1.48 \left[\frac{1.0001^3}{3}+\frac{1.0001}{\widehat B^2}\right]<0.494.
$$

This contradicts the proposed crossing. The factor 26 is a proof allowance. The physical coupling has stayed fixed. At a handoff with $a|u|\ge0.18$ the archived small-bias density ratio for 16 degrees of freedom and bias at most 0.1 therefore exceeds $5.77\times10^9/26^4>12{,}600$. The energy target comparison above requires no handoff speed floor.

## Numerical cold controls

The original tighter result still applies on the interpolated cold drives. There $|A_f|+\mathrm{TV}(A)<1.48$, so the density is below $1.6\times10^{-24}$ and the small-bias shortfall exceeds 5.77 billion at the specified speed. The final column gives the speed product after a hypothetical 1% kinetic debit as a conservative comparison. No such debit was applied in the launch.

| Mixture | Steps | Cut time | $W$ | Variation plus final magnitude, rounded up | $au\sqrt{0.99}$, rounded down |
|---|---:|---:|---:|---:|---:|
| 0 | 4096 | 0.01083342 | 1.3574142 | 1.47410 | 0.18703 |
| 0 | 8192 | 0.01083342 | 1.3574144 | 1.47410 | 0.18703 |
| 1 | 4096 | 0.01093661 | 1.3630489 | 1.46534 | 0.18168 |
| 1 | 8192 | 0.01093662 | 1.3630493 | 1.46534 | 0.18168 |

Run the following from the study directory to check the rational inequalities and reproduce all four controls.

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B uniform_control.py
~~~

The numerical checks use [the archived launch](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_GAUGE_HEATING_20261212/launch.py) and the archived variation estimate for piecewise linear $a,u$. They do not enclose continuum trajectories. This calculation covers one uniform nonlinear configuration. Spatial modes, a preexisting gas, or later climbs require separate analyses.

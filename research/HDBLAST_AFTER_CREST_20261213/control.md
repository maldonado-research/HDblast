# How the descent of a scalar field changes the outcome in a radiation fluid model

**At fixed damping, on the same incoming record, the scalar reaches the same crest with the same speed. Changing only the shape of the potential past that point can prevent expansion.** A second test shows how two bounces can lead to very different amounts of expansion even when both shells subsequently become dominated by a radiation fluid.

This is a reduced numerical control with two conditional analytic tests. We remove all coherent waves and charged states. The damping and the receiving fluid are assumptions. Neither the damping rate nor the existence of a thermal bath follows from the quantum calculation. The parameter choices include examples selected after inspecting outcomes. Their counts are not probabilities.

## Matched experiments

Each number below uses the 16,384 input grid. Both input grids give the same event classifications. Times are in proper model units **from the last sample**, with the incoming amplitude set to zero immediately afterward. The samples just before that cut can be nonzero. Outgoing power continues.

At damping $\Gamma=1$, signal 0 reaches the crest at 0.011313 with velocity 0.016712. Signal 1 reaches it at 0.011852 with velocity 0.014811. The scalar position there is $D=.0012$. These numbers apply to every row of this table.

| Continuation beyond the crest | Signal 0 | Signal 1 |
|---|---|---|
| Same cubic | Potential reaches zero at 0.02304 during contraction | Same at 0.02408 |
| Quadratic descent with $m=.05$ | Bounce at 3.76373, radius fraction .977885 | Bounce at 3.75560, radius fraction .977679 |
| Quadratic descent with $m=.08$ | Contraction rate reaches $H=-.03$ at 10.66703 | Same at 10.87129 |

Both $m=.05$ cases reach 5000 with more than 99.99% of the shell material energy in radiation. The $m=.08$ cases at that same damping meet the rejection test in Section 2. The cubic comparison follows the specified polynomial literally. The quadratic continuations change the field law after the crest. The [earlier position restriction](../HDBLAST_MANY_WAVES_20261213/turn.md) on the descending cubic does not apply to those continuations.

### A bounce, a radiation era and sufficient expansion are separate tests

For $m=.08$, the following changes use **one constant damping rate per run**, starting at contact. Comparing different rates changes the ascent too. A maximum is a return from expansion to contraction. The last two columns use $Q=a r^{1/4}$, with radius $a$ and radiation density $r$, at time 5000. A dash means the first expanding phase ended earlier.

| Damping | Signal 0 | Signal 1 | $Q$ for 0 | $Q$ for 1 |
|---:|---|---|---:|---:|
| 1.30 | Maximum at 7.988 | Maximum at 9.192 | — | — |
| 1.42 | Maximum at 19.014 | Expanding | — | $2.0295\times10^{15}$ |
| 1.43 | Expanding | Expanding | $6.9758\times10^{14}$ | $3.3541\times10^{15}$ |
| 1.44 | Expanding | Expanding | $2.3205\times10^{15}$ | $5.1683\times10^{15}$ |

At 1.43 the two bounces occur at 4.4780 and 4.3525. The radiation fraction first reaches one half in the late integration at 1009.37 and 1012.11. Yet the logarithmic radius gains from contact to 5000 differ by about 1.57, enough to put the two histories on opposite sides of the [earlier curvature test](https://github.com/maldonado-research/HDblast/blob/d6a50c9e8f90b96360e22bfc9d8c54b17659b285/research/HDBLAST_HEAT_RESPONSE_20261212/scales.md).

That test requires $Q\ge 1.519274016\times10^{15}$, rounded, for a trial physical length of 50 micrometres and a closed homogeneous universe with present curvature magnitude at most .005. It assumes immediate visible thermal equilibrium at the cut, conserved subsequent comoving entropy, $g_\rho=g_s=106.75$, $g_{s0}=3.91$, $T_0=2.7255$ K and $H_0=67.4$ km/s/Mpc. With these illustrative choices, repairing the lower result at 1.43 would require an additional entropy factor of about $(Q_{\min}/Q)^3=10.3$. Section 3 limits subsequent heating under the same equations. No comparison to a measured expansion history is made here.

The [full table](control.csv) includes two other failure modes. With zero damping and $m=.05$, both fields cross the crest but the shells keep contracting. At $\Gamma=3$ both fields turn back below the crest on their first climb. At $\Gamma=2$ only signal 1 fails that climb. We stop at the first such failure, leaving later climbs open. At $\Gamma=.60$, $m=.05$, both shells bounce briefly, then contract again. These sampled cases do not identify unique thresholds.

## 1. Dynamics

Use the archived [input amplitudes](../HDBLAST_PAIR_SOURCE_20261213/previous/inputs.zip) and contact radii, expansion rates and gap masses in the [shell model](../HDBLAST_MANY_WAVES_20261213/model.md). Start with $\phi=u=r=0$. A dot denotes proper time derivative, $u=\dot\phi$, $H=\dot a/a$. The radiated power from the scalar feeds a fluid of pressure $r/3$. With $x=10^6\phi$ set
$$
 b=95(x^2+.01)^{-.1}/(1+(x/69)^2),\quad F=j^2,\quad L=(j-bu)^2,\quad e=V+u^2/2+r .
$$
Here $j$ is the linearly interpolated incoming amplitude and $L$ is the reflected power. The gap mass is $M$. Retain the [earlier fluid equations](https://github.com/maldonado-research/HDblast/blob/d6a50c9e8f90b96360e22bfc9d8c54b17659b285/research/HDBLAST_RETURN_FEEDBACK_20261212/scan/check.py) with variable choice of the constant $\Gamma\ge0$,
$$
 \begin{aligned}
 \dot u &=2bj-(3H+b^2+\Gamma)u-V_\phi,&
 \dot r&=\Gamma u^2-4Hr,\\
 \dot H &= a^{-2}-2M/a^4-(1+e)(3u^2+4r)-F-L,&
 \dot M&=-2a^4[(1+e+H)F-(1+e-H)L].
 \end{aligned}
$$
The identities used to check the solution are
$$
 \dot e=F-L-H(3u^2+4r),\qquad
 H^2+a^{-2}=e(2+e)+M/a^4 .
$$
Thus damping only transfers energy between components. The data prescribe the incoming history without feedback from this modified receiver into the emitter.

For all $\phi\le D$ let $V=P(\phi/D)^2(3-2\phi/D)$, $P=.01272$. Either keep this cubic or, for $\phi>D$, set $W=.00003$, $z=(\phi-D)/W$ and
$$
 S=\begin{cases}
 Wz^3(1-z/2) & z<1,\\
 \phi-D-W/2 & z\ge1,
 \end{cases}
 \qquad V=\tfrac12(\sqrt{2P}-mS)^2 .
$$
The value and slope agree at the crest. The parameter $m$ controls the slope of the descent and the distance to the quadratic minimum $\phi_*=D+W/2+\sqrt{2P}/m$. The choice $m=.05$ gives the [previous continuation](https://github.com/maldonado-research/HDblast/blob/d6a50c9e8f90b96360e22bfc9d8c54b17659b285/research/HDBLAST_RETURN_FEEDBACK_20261212/post/check.py).

## 2. When continued contraction excludes recovery

These are analytic implications **if a regular state satisfying the stated inequalities is reached**, with the exact constraint, the same fluid and potential laws and $j=0$ thereafter. The integrations reaching those states are numerical.

**Continuing the unbounded cubic.** On reaching $1.5D$ with $u>0$, $H<-.013$ and $e>0$, the scalar cannot reverse because $-V_\phi>0$ at any candidate first zero of $u$. Throughout this descent $b^2<.0011$ and $V\le0$. The energy identity gives $\dot e=-(b^2+3H)u^2-4Hr\ge0$ while $H\le-.013$. The constraint gives
$$
 \dot H=-a^{-2}-2H^2+4V(1+e)-2e^2-(1+e)u^2-L<0 .
$$
This preserves the hypotheses and excludes a bounce for as long as the smooth equations continue. A different stabilization of the negative potential would require a new calculation.

**Descending toward a quadratic minimum.** Subscript $c$ denotes any checkpoint with $H_c<0$, $D+W<\phi_c<\phi_*$, $u_c>0$, $r_c\ge0$. Define
$$
 q=(a/a_c)^2,\quad q_g=M_c/a_c^2,\quad
 \delta=a_c^{-2}-4V_c-2V_c^2 .
$$
Suppose $0<q_g<1$ and $\delta>0$. Until the scalar reaches the minimum its velocity remains positive by the sign of $-V_\phi$ at zero velocity. On this descending segment, using $4V(1+e)-2e^2=4V+2V^2-2(e-V)^2$, contraction gives
$$
 \ddot q=2q(\dot H+2H^2)\le-2\delta,\quad
 -\dot q\ge 2\sqrt{H_c^2+\delta(1-q)},\quad
 e\le e_c q^{-3}.
$$
The second inequality follows by multiplying the first by the negative $\dot q$ and integrating. The last follows from $\dot e\le-6He$. The travel before $q=q_g$ is bounded by integrating $\sqrt{2e}$ over time,
$$
 B=\frac{\sqrt{2e_c}}{2}\int_{q_g}^1\frac{q^{-3/2}\,dq}{\sqrt{H_c^2+\delta(1-q)}}
 =\frac{\sqrt{2e_c}}{H_c^2+\delta}
 \left(\sqrt{\frac{H_c^2+\delta(1-q_g)}{q_g}}+H_c\right).
$$
If $B<\phi_*-\phi_c$, reaching the minimum first is impossible. At and after $q_g$ the gap equation gives $M\ge M_c$ during contraction, while the quadratic is nonnegative. At $q_g$ the shell is still contracting, and at smaller radii $H^2\ge M_c/a^4-a^{-2}>0$. Thus there can be no regular first turn. The same test permits any subsequent nonnegative damping rate that retains the balance equations.

The 12 runs marked **blocked** use $H_c=-.03$. In every one, $B<1.2671$ and the distance to the minimum exceeds 1.783. This test needs no assumption about the potential staying below the crest after passing the minimum.

## 3. How much more radiation can the surviving shells acquire?

The following bound applies to the 10 runs still expanding at time 5000 with $m=.08$ and $\Gamma=1.42,1.43,1.44$. It assumes the same homogeneous equations with no new input, fluid or change of potential. It is a conditional statement, separate from the accuracy of the calculated states. Here subscript 0 denotes **the cut at 5000** and $s$ denotes elapsed time from it. Write
$$
 w=M/a^4,\quad d=\phi_*-\phi,\quad v=u/d,\quad
 U=e-r=\tfrac12(m^2+v^2)d^2.
$$
Use the exact constraint, $Q_0>10^{14}$, $H_0>0$, $1<\phi_0<\phi_*$, $.004<v_0<.005$, $0<e_0<10^{-8}$, $0<w_0/r_0<10^{-12}$ and $U_0/r_0<10^{-11}$. The [driver](control.py) checks these conditions numerically.

While expanding, $\dot e\le-L$, so $H^2\le e_0(2+e_0)+w_0+2(1+e_0)e_0<.001^2$ by integrating $\dot w=-4Hw+2(1+e-H)L$. In particular $w$ stays positive. For $\phi>1$ the port satisfies $b^2<10^{-12}$. Now
$$
 \dot v=m^2-(3H+\Gamma+b^2-v)v,\qquad \dot d=-vd .
$$
The derivative points strictly inward at both endpoints of $(.004,.005)$. Thus $d$ stays positive and decreases at least exponentially as $d_0\exp(-.004s)$. As $a/a_0\le\exp(.001s)$, this gives $a^4U\le1.002a_0^4 U_0$. The radiation gain is bounded by
$$
 0\le Q^4-Q_0^4=\int_0^s a^4\Gamma u^2\,ds'
 \le a_0^4 U_0\frac{2(1.44)(.005)^2}{(.08)^2(2(.004)-4(.001))}
 <3a_0^4 U_0 .
$$
In particular $Q/Q_0<1+8\times10^{-12}$. Any further expansion under these same assumptions cannot repair the lower result for signal 0 at 1.43.

There is also a finite upper radius. Since $dM=2(1+e-H)b^2\,d(Q^4)/\Gamma$, one has $M<2\times10^{-12}Q_0^4$. Consequently
$$
 a^2\le(2+e)a^4 e+M
 <2(1+3\times10^{-9})^2 Q_0^4 .
$$
Expansion cannot last forever. The variables are bounded on this branch and $a$ stays positive. If it lasted forever, $V$ would tend to zero while $a^{-2}$ retains a positive lower bound, forcing $\dot H$ uniformly negative by the equation in Section 2. The first zero of $H$ also obeys $a^2\ge2Q_0^4$ by the constraint. At that zero $4V+2V^2<a^{-2}$ since $a^4V\le1.002a_0^4U_0$, $a^2\ge 2Q_0^4$, and the cut has $Q_0>10^{14}$ in these runs. Hence it is a maximum. The ratio of that radius to $\sqrt{2}Q_0^2$ is between 1 and $1+3\times10^{-9}$ for the exact solution with the stated initial bounds. This conditional narrow interval does not give that many accurate digits for $Q_0$ from an input waveform. Matter, vacuum energy or additional entropy production can change this prediction.

### Why enforcing the constraint matters

The late estimate assumes an **exactly constrained** state. The numerical driver uses the positive constraint root after time 25. For perspective, if one carried a constant positive residual $\Delta$ into the late constraint as an extra term, then for $y=a^2$ and $M\ge0$,
$$
 a^4 H^2\ge \Delta y^2-y+2Q_0^4 .
$$
This excludes any zero for $\Delta>1/(8Q_0^4)$. At rate 1.43 the two thresholds are about $5.3\times10^{-61}$ and $9.9\times10^{-64}$. The initial binary input residual alone is about $2.2\times10^{-18}$. It is a rounding effect. One cannot infer the far future by extrapolating that residual as physical energy. This sensitivity is also why the numerical trajectory up to time 25 and the conditional maximum-radius theorem should be distinguished.

## 4. Reproduction and numerical limits

Run **python -I -B control.py** with NumPy and SciPy. The script checks the input digest, evolves all 52 rows twice and compares them with [control.csv](control.csv). Its ascent, event, maximum and equality columns use elapsed proper time after the cut at the last sample. The ascent column marks the crest or the first stall below it. The next event is either $H=0$, the downward crossing of $H=-.03$ or the zero of the descending cubic. The radius column is a ratio to contact. The bound and distance columns refer to Section 2. At 5000 the columns give $\log(a/a_{\rm contact})$, $r/e$ and $Q$. Blank entries concern events that were absent or outside the calculation.

* During the input, classical fourth-order Runge–Kutta takes one or two steps per linear segment. Afterward DOP853 is restarted at the crest and at the end of the splice. Refinement halves maximum steps and tightens tolerances. Through the last event or time 25, the maximum sampled absolute residual in the constraint or the integrated energy balance was below $5\times10^{-13}$.
* For branches still expanding at 25 the solver uses logarithms of $a,d,r,w$ and evolves $v$. It takes the positive constraint root for $H$ and integrates the separate $\dot H$ equation as a check. LSODA and DOP853 reach 5000 with the sampled expansion rate discrepancy below $10^{-9}$. This continuation presumes a positive root throughout and checks its positivity at solver evaluations.
* In recorded outputs the largest absolute change divided by the larger of one and the absolute refined value was below $10^{-6}$ for solver refinement and .0012 for input refinement. The event checks and sampled residuals are numerical diagnostics. They do not enclose the full trajectory or demonstrate convergence to a physical continuum.

# A return line that starts empty and tracks the whole beam

[Study](README.md) · [Rational bounds](launch.py) · [Stationary calculation](frozen/README.md) · [Earlier pressure law](../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md)

**A sufficiently short line allows the prescribed outgoing field in an ideal envelope model.** This construction works from source age 0 to 0.8, including the motion of both edges of the beam. Its chief cost is high circulating power. Almost the entire required output is already present in the direct component. A restriction on that component relative to the required output rules this example out.

This is a test of energy, normal force and instantaneous spectral capacity. We grant independent carrier labels, phase control, persistent random amplitudes and immediate local recovery of unused energy. We assume the linear row equations hold over the entire band even far from resonance. Those choices are consequential. They supply neither a microscopic thermal source nor a physical feedback device.

## Beam and material

Use the [earlier angular and shell functions](../HDBLAST_CAUSAL_STEERING_20261226/source.md) with no additional time smoothing. Set the speed of light and anti-de Sitter radius to one. Time $s$ is source proper time, power and energy are per unit proper area. Write $w=\sin^2(5\pi s)$ up to $s=0.1$, then $w=1$, and $\xi=\int_0^s w(t)dt$. With $e=1.8$, $A=\sqrt{1+e^2}$, $g=3A/e-e/A$ and $\Sigma_r=0.10278215$, set
$$
\Sigma_i=(A-\sqrt{A^2-8/e^2})/(2e),\quad
\Sigma=g/[8+(g/\Sigma_i-8)\exp(g\xi)],\quad
J_0=\Sigma(g-8\Sigma),\quad J=wJ_0=-\Sigma'.
$$
Let $C=800(\Sigma/\Sigma_r)^{5/2}$, $f=1.01J_0/C$. Use the [steering command](../HDBLAST_POSITIVE_TRACKING_20261227/capacity/capacity.md) of amplitude at most 0.004 with any fixed nonnegative causal response of mass at most one. Call the resulting deflection $a$. For uniform power quantile $v$ the original target is
$$
\ell=10^{-8}+[a(2-a)]^{3/2},\quad G(v)=v+[v^{1/3}+1-(1-v)^{1/3}]/8,
\quad q=\sin^3\theta=\ell+fG(v),\qquad F=J/(fG').
$$
Use $F=0$ off the beam. Equal branches emit $F/2$ each. This is the ideal moving target itself, without the clipping error of a store that releases intensity exponentially.

The external normal momentum current is $J(1-\bar D)$ with $\bar D=\int_0^1[1-\sqrt{1-q^{2/3}}]\,dv$. All returns remain internal. With total internal radiation density $B$ and isotropic surface pressure $B/3$, the stationary junction and the sum of material and store energies give
$$
V_*=\frac{eJ_0}{6(A-2e\Sigma)}(1-w+w\bar D),\quad
V=V_*-B/3,\qquad U=\Sigma-V_*-2B/3 .
$$
Material pressure equals $U$, the work store has pressure $-V$, and $V\ge0.000005$ is required. No reflected beam escapes through an extra face. We grant balanced internal momentum and negligible hardware stress. A directed guide across the surface or a radial flight in the bulk needs its own stress tensor and support forces.

## Prescribed outgoing amplitudes

At each $q\ge10^{-8}$ in the union swept out so far, retain angular frequencies $\omega_n=\sqrt{n^2-1}/(1.8q^{1/3})$ in $[680000,22560000]$ for integer $n\ge2$. Even and odd values of $\lfloor\omega_n/80000\rfloor$ give the branches of energy lifetime $T=0.00016$ and $0.00032$. Each $n$ includes $n^2$ copies. Use a conservative temperature
$$
\Theta=10^6\sqrt{l\Sigma/\Sigma_r},\qquad l=0.997-0.24(1-w).
$$
We check $l\Sigma\le U$ below. At fixed $q$ let $P_n$ be the [thermal power per direction](../HDBLAST_RESONATOR_BUDGET_20261227/split/split.md) including multiplicity at this temperature. Thus $P_n$ is proportional to $(n\omega_n)^2/[\exp(\omega_n/\Theta)-1]$ with a time-independent prefactor. In each branch set
$$
\alpha_n=\sqrt{P_n/\sum P_n},\quad K=\sqrt{J_0/(2f)},\quad
N_n=K\alpha_n,\qquad y_n=N_n\sqrt{w/G'}.
$$
The outward amplitude is $-y_n$ in the carrier frame. Set $y_n=0$ outside the current beam. The normalization gives $\sum |y_n|^2=F/2$ in that branch. Each identical copy receives $1/n$ of the displayed amplitude and an independent zero-mean unit-variance complex multiplier constant in time. These factors cancel from the mean power equations. This is a specific unequal-time covariance. Instantaneous Planck powers do not imply it. Off the beam a label can still require a small input to cancel the remaining field. Such access is allowed on the swept union. Before steering, this is just the expanding cone.

## Causal inverse and energy ledger

Suppress the carrier index. With $\delta=\omega-1000$, $u=1/\sqrt5$, $d=2u/5$ and $c=11u/5$, let $x$ be the incident field at the row, $h$ its state, $r$ the return, and $p$ the fresh field. The [two-port equations](../HDBLAST_THERMAL_RESONANCE_20261227/angular.md) and the new mixer are
$$
Th'=-(1/2+iT\delta)h+ux,\quad
y=dx+0.8h,\quad r=cx-0.6h,\quad
x=dp+czr(s-\Delta),\qquad z=\lambda e^{-i\omega\Delta}.
$$
Here $0<\Delta\le2\times10^{-10}$ and $0.9999\le\lambda\le1$. Attenuation occurs at the end of the line. Use zero history. Eliminating $x$ with the prescribed $y$ gives a stable inverse with $\gamma=2.5/T$,
$$
h'=-(\gamma+i\delta)h+\gamma y,\quad
r=5.5y-5h,\qquad
p=y+2.5h+5.5[r-zr(s-\Delta)] .
$$
All inputs depend on present and past values only. Substitution gives the desired output, and the forward solution is unique by advancing one delay interval at a time. This operation presupposes the ability to imprint the computed complex envelope on every carrier. It does not measure an unknown returning random field to predict future noise.

For each carrier $B_n=T|h|^2+\int_{s-\Delta}^s|r(t)|^2dt$. The bare row obeys $T(|h|^2)'=|x|^2-|y|^2-|r|^2$. The other mixer output is $b=-cp+dzr(s-\Delta)$, so
$$
 B_n'=|p|^2-|y|^2-|b|^2-(1-\lambda^2)|r(s-\Delta)|^2 .
$$
Integrate over $q$ and sum both classes. Unused power and line losses return locally. The net draw is $J+B'$ and $U'=-J-B'-V'$. Internal encounters contribute no additional external normal impulse. A complete implementation must also account for the entropy of these correlated returns, the work to control the feed, and any momentum stored by the apparatus.

## Uniform bounds, including the moving edges

The [prior velocity estimate](../HDBLAST_POSITIVE_TRACKING_20261227/capacity/capacity.md) gives $|(\ell'+f'G)/f|\le102.8$. By symmetry and $G'\ge1.1322$, we have $1/\sqrt{G'}<0.94$ and
$$
 \left|\frac{d}{dG}(G')^{-1/2}\right|
 =\frac{|G''|}{2(G')^{5/2}}\le\frac{24^{5/2}}{72}<39.2 .
$$
For the latter use $x=\min(v,1-v)$, $|G''|\le x^{-5/3}/36$ and $G'\ge x^{-2/3}/24$. The zero extension is Lipschitz. No jump term arises when a direction first becomes active or leaves the beam.

Throughout $0.064<\Sigma<0.203$, $|\Sigma'/\Sigma|<2.56$, $|w'|<16$ and $680000<\Theta<1410000$. Thus $|(\log\Theta)'|\le(2.56+0.24(16)/0.757)/2$. The logarithmic slopes of $P_n$ have the same sign and magnitude at most $(1+22.56/0.68)|(\log\Theta)'|$. Subtract their power-weighted mean and divide by two for the slope of $\alpha_n$. Including $K$, this gives $|N_n'|\le100N_n$. With $|(\sqrt w)'|<16$, $|y'|\le4200N_n$ almost everywhere.

Put $m=\gamma/(\gamma+i\delta)$. Integration by parts in the causal convolution gives
$$
h=my-m\int_0^s e^{-(\gamma+i\delta)t}y'(s-t)\,dt .
$$
On a band $[L,H]$ define $\mu=15625/(L-1000)$, $E=4200/[(L-1000)(1-100/7812.5)]$. Then $|m|\le\mu$, $|h-my|\le EN_n$, and $|h|<0.028N_n$. Differentiating the convolution with zero initial amplitude gives $|h'|\le4200N_n/(1-100/7812.5)$. Over one delay $N_n(s-t)/N_n(s)\le e^{100\Delta}$. Hence $|r-r(s-\Delta)|\le10.5(4200)(1.02)\Delta N_n$, including the initial interval.

## Fresh power and pressure

The coefficient of $y$ in $p$ after extracting the delayed difference and $h-my$ is $1+2.5m+30.25(1-z)$. Set $D=H\Delta$ and $\epsilon=0.0001$. Its real part is positive and at most $1+2.5\mu^2+30.25(\epsilon+D^2/2)$. Its imaginary terms have opposite signs since $\delta>0$ and $0\le\omega\Delta<\pi$. Bound the magnitude of their sum by $\max(2.5\mu,30.25D)$. Denote the Euclidean norm of the two bounds by $M$. Since $|1-z|\le D+\epsilon$, we obtain
$$
 |p|/N_n\le0.94M\sqrt w+2.5E+27.5(D+\epsilon)(0.94\mu+E)+5.5(10.5)(4200)(1.02)\Delta .
$$
The [retained thermal estimate](../HDBLAST_RESONATOR_BUDGET_20261227/switch/cutoff.md) gives $\sum P_n>C l^{5/2}(0.4745-1/96)$ in each branch. As $K^2=C/2.02$, it suffices to square the last amplitude bound and compare to $0.995(2.02)(0.4745-1/96)[1-2.5(1-l)]$. Their difference, allowance minus demand, is concave in $\sqrt w$. The [checker](launch.py) uses both endpoints and two frequency bands split at 4000000. The smaller slack exceeds 0.00022. Thus $|p|^2<0.995P_n$ individually.

For storage, the swept interval has length at most $5f$ because $f$ increases, the shift is below 0.000716 and $f>0.000199$ once steering begins. Thus the integrated sum of $N_n^2$ is at most $5J_0$. Use $|r|\le(5.5(0.94)+5(0.028))N_n$ and $|J_0'/J_0|<2.56$ in the line integral. Even charging both lifetimes at 0.00032 gives **$B<0.0000013J_0$**. Finally $\bar D\le0.0071$ and $e(g-8\Sigma)/[6(A-2e\Sigma)]$ is below 0.336 overall and 0.24 during turn-on. These imply $U/\Sigma\ge l$. Also $\bar D\ge0.3f^{2/3}$ by $G(v)\ge v$. Since $f$ increases from above 0.000044, use $f>0.00004$, $e/[6(A-2e\Sigma)]>0.145$ and $J_0>0.13$. This gives $V>0.000005$ throughout.

## A necessary loss test for the same field

On $[0.10001,0.52]$, the swept length is $1.25f$ and $J=J_0$. Write norms over all labels and directions. Since $\|h\|\le0.028\sqrt{1.25J}$, the reverse triangle inequality gives
$$
 \|dx\|^2=\|y-0.8h\|^2>0.95J,\qquad \|r\|^2=\|5.5y-5h\|^2>28.5J.
$$
The direct term violates a separate cap of $0.04008J$ by a wide margin. This is how a small bare coupling acts like a broadband direct route after many passes. The return power also implies that **losing 1% of the power on each flight fails** for these output histories with the same row, line and initial conditions, even with another passive memoryless mixer with no extra ports or initial energy. The inverse fixes $h,r$ independently of the mixer. Integrate the energy balance over the stated interval. Drop the nonnegative final inventory and dump. Allow the initial inventory above, and for the loss term use only returns launched before the last $\Delta$ of the interval. The minimum gross fresh energy exceeds the [upper bound](../HDBLAST_THERMAL_RESONANCE_20261227/force.md) of $1.264\int J\,ds$. Local absorption returns energy to the material but cannot raise the stipulated instantaneous gross port limit. The gap between the sufficient and excluded losses remains open. Different output phases or spectral allocations change this inverse.

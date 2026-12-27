# A coherent launch with delayed reuse

[Study](../README.md) · [Longer flights](cutoff.md) · [Rational checks](check.py) · [Earlier shell law](../../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md) · [Angular supply](../../HDBLAST_POSITIVE_TRACKING_20261227/capacity/capacity.md)

**The flight time $\Delta=\pi/80000$ is compatible with the pressure reserve in an ideal coherent model.** Two controlled rows per direction start from empty, reproduce the full unsmoothed directional output through age 0.52 and charge every return to the shell throughout its flight. The fresh power needed at each angle in each branch is below 45.2% of the continuum thermal power scale there. The direct wave alone carries less than 3.979% of the net output in aggregate.

The construction assumes prepared complex fields. It grants free changes of detuning, phases and rotations, including at the mixer that receives the delayed wave. Those operations preserve energy in the envelope equations. A temperature or an intensity bound cannot establish the required coherence. No thermal synthesis, switching cost, entropy balance, propagation geometry for the line or behavior after steering begins is proved.

## Shell and aperture

Use emitter proper age $0\le s\le0.52$ in units with light speed and anti-de Sitter radius one. Set
$$
 w=\sin^2(5\pi s)\quad(s\le0.10),\qquad w=1\quad(s>0.10),
 \qquad \xi=\int_0^s w(t)\,dt .
$$
For $e=1.8$, $A_0=\sqrt{1+e^2}$, $g=3A_0/e-e/A_0$, and $\Sigma_r=0.10278215$, use
$$
 \Sigma_i=\frac{A_0-\sqrt{A_0^2-8/e^2}}{2e},\qquad
 \Sigma=\frac{g}{8+(g/\Sigma_i-8)\exp(g\xi)},\qquad
 J_0=\Sigma(g-8\Sigma),\qquad J=wJ_0=-\Sigma'.
$$
Write $C=800(\Sigma/\Sigma_r)^{5/2}$, $W=C/2.02$, $f=1.01J_0/C$ and $\ell=10^{-8}$. In $q=\sin^3\theta$ let
$$
 q=\ell+fG(v),\qquad G(v)=v+[v^{1/3}+1-(1-v)^{1/3}]/8,
 \qquad 0<v<1 .
$$
The required power per area per $dq$ **in each branch** is
$$
 F=\frac{J}{2fG'(v)}=W\frac{w}{G'(v)},\qquad \int F\,dq=J/2 .
$$
All fresh and recycled amplitudes stay at their own $q$. The only aperture for fresh power is $\ell<q<\ell+1.25f$. It expands because $p=f'/f=w(3g/2-4\Sigma)\ge0$. A direction outside it has zero state, input, output and line history. At the opening of a direction $\sqrt F$ grows continuously with bounded slope. We use the equations almost everywhere in time, allowing a step in the input at entry or at age zero. Values on the angular endpoints do not affect the integrals.

The resulting outward normal stress is $J(1-\bar D)$, where
$$
 \bar D=\int_0^1 [1-\sqrt{1-(\ell+fG(v))^{2/3}}]\,dv .
$$
Assume the resonators and flight lines are internal to the shell and have surface pressure one third of their combined energy per area $S$. Assume no additional externally applied normal traction. For $K=e/[6(A_0-2e\Sigma)]$ the required reserves and material density are
$$
 V_*=KJ_0(1-w+w\bar D),\qquad
 V=V_*-S/3\ge 5\times10^{-6},\qquad U=\Sigma-V_*-2S/3 .
$$
These are constitutive assumptions. A line carrying a separate normal force or support stress changes the junction test.

## Two rows and a lossless line

For each branch at each $q$, write $u=1/\sqrt5$, $b=2u$, and use
$$
 T h'=(-1/2+iT\nu)h+ux,\qquad
 y=d(x-uh)+c b h,\qquad
 r_{\rm out}=c(x-uh)-\overline d b h,
 \qquad c=\sqrt{1-|d|^2}.
$$
Here $x$ includes reused power. Put $X=|x|^2$, $R=|r_{\rm out}|^2$, $B=T|h|^2$. Then $X=|y|^2+B'+R$. The line receives **all** of $R$ before reuse or disposal. It returns the amplitude after a fixed delay $\Delta$, up to a known phase, with line energy $L=\int_{s-\Delta}^s R(t)\,dt$. Histories before age zero vanish.

Write $R_-=R(s-\Delta)$. A unitary two-port mixer acting on the delayed amplitude and a prepared fresh amplitude can produce $x$ and a local dump with powers
$$
 P_{\rm fresh}=[X-R_-]_+,\qquad P_{\rm dump}=[R_- - X]_+ .
$$
Indeed the input and output vectors have the same norm. Map their normalized directions to each other and complete each to an orthonormal basis. When both vanish the mixer may be the identity. The local dump goes back to the material. Hence
$$
 P_{\rm fresh}-P_{\rm dump}=F+(B+L)',\qquad
 S=\sum_{\rm branches}\int (B+L)\,dq
$$
once the prescribed output is reached. The control below specifies the waveforms and thus also the delayed input to each mixer. There is no advance signal required.

## Constructing the controls

Use $h=a\sqrt F$ real, with a different state amplitude and rotation cap in each branch.

| Energy lifetime $T$ | $a$ | $z$ |
|---:|---:|---:|
| 0.00016 | 1.025 | 0.016 |
| 0.00032 | 0.92 | 0.032 |

Define $t=0.3+T\partial_s\log\sqrt F$ at fixed $q$ where $F>0$. For a squared rotation coefficient $0<\lambda\le z$ write
$$
 l(\lambda)=1-a\sqrt{0.8(1-\lambda)},\qquad
 k(\lambda)=\frac{l(\lambda)}{a\sqrt{5\lambda}} .
$$
Both rows have $0.8a^2<1-z$. Thus $k$ decreases from infinity to $k(z)>0.3$. Take
$$
 \lambda_0=\frac{0.4z}{0.4+[t-0.3]_+} .
$$
Use $\lambda=\lambda_0$ if $|t|\le k(\lambda_0)$. Otherwise reduce $\lambda$ until $k(\lambda)=|t|$. Choose
$$
 T\nu=\sqrt{k(\lambda)^2-t^2},\qquad
 x=\sqrt5\,h(t+0.2-iT\nu),\qquad d=\sqrt\lambda\,e^{-i\arg(x-uh)}.
$$
The state equation holds by substitution. The phase choice gives $d(x-uh)=l(\lambda)\sqrt F$, so $y=\sqrt F$. Near a rapidly opening edge the second rotation rule sets $\nu=0$ and permits arbitrarily small $\lambda$. The large logarithmic derivative does not make $x$ singular, since $\partial_s\sqrt F$ is bounded.

Put $r=l(z)^2/z+0.8a^2-1$. The actual return and the direct wave alone obey
$$
 R=rF+E,\qquad E=\left[\frac{l(\lambda)^2}{\lambda}-\frac{l(z)^2}{z}\right]F\ge0,
$$
$$
 \frac{|dx|^2}{F}=l(\lambda)^2+\lambda a^2(0.2+2t)
 \le l(z)^2+0.8za^2=z(1+r).
$$
The second bound uses $\lambda\le\lambda_0$. The mean of the two right sides is below 0.03979. This ratio compares direct power in isolation with output power in the presence of interference.

## Bounding the extra return

Write $H=\sqrt F$ and
$$
 A=2.5l(z)^2/z,\qquad M=5a^2\frac{k(z)^2}{k(z)^2-0.09}.
$$
Then
$$
 0\le E\le\max\{AT H[H']_+,\ M T^2 (H')^2\}.
$$
For $\lambda=\lambda_0$, use $l(\lambda)\le l(z)$ and the definition of $\lambda_0$. In the second case $E/F=5a^2(t^2-k(z)^2)$. Completing the square gives $t^2-k^2\le k^2(t-0.3)^2/(k^2-0.09)$ for $k>0.3$.

To bound the derivatives, put $m=\sqrt w$, $\gamma=5w(g-8\Sigma)/4$. Since $v'=-pG/G'$,
$$
 \frac{H'}{\sqrt W}=\frac{m'-\gamma m}{\sqrt{G'}}
       +\frac{pGm}{2}\frac{G''}{(G')^{5/2}},\qquad
 \frac{F'}{W}=\frac{w'-2\gamma w}{G'}
      +pGw\frac{G''}{(G')^3}.
$$
Here $0\le pG\le4.8$, $|m'-\gamma m|<15.72$, $0\le w'<15.72$. For $x_0=\min(v,1-v)^{1/3}$, $y_0=(1-x_0^3)^{1/3}$, let $D=x_0^2+[1+(x_0/y_0)^2]/24$. Then
$$
 \frac1{G'}=\frac{x_0^2}{D},\qquad
 \frac{|G''|}{(G')^3}=\frac{x_0[1-(x_0/y_0)^5]}{36D^3},\qquad
 \frac{|G''|}{(G')^{5/2}}=\frac{1-(x_0/y_0)^5}{36D^{5/2}}.
$$
Use $D\ge x_0^2+1/24$. The resulting upper bound for the middle term peaks at $x_0=1/\sqrt{120}$. Also $G'$ is smallest at $v=1/2$. These give the following upper bounds.

| Region | $1/G'$ | $[F']_+/W$ | $\lvert H'\rvert/\sqrt W$ |
|---|---:|---:|---:|
| $x_0\le0.4$ | 0.794 | 114 | 204 |
| $x_0\ge0.4$ | 0.884 | 23 | 24 |

For the line cost, integrating is more efficient. Use $dq=fG'\,dv$ and $fW=J_0/2$. The integral of $[G'']_+/(G')^2$ is $1/G'(1/2)<0.884$. Thus
$$
 \frac{2}{J_0}\int H[H']_+\,dq
 \le 15.72+2.4(0.884)<18 .
$$
Also
$$
 \int_0^1 \frac{(G'')^2}{(G')^4}dv
 \le 1536\int_0^\infty(1+24x^2)^{-4}dx
 =\frac{1536\cdot5\pi}{32\sqrt{24}}<154,
$$
by substituting $x_0$ on each half. Squaring the two terms in $H'$ with a factor of two gives
$$
 \frac{2}{J_0}\int(H')^2\,dq\le 2(15.72^2+2.4^2\cdot154)<2304.
$$

## Pressure and fresh power

For ages within the last flight, $J_0$ and $J$ are at most 1.00011 times their current values since $(\log J_0)'=w(16\Sigma-g)\ge-2.56$ and $w$ increases. Summing both branches,
$$
 S\le\sum\frac{(Ta^2+1.00011\Delta r)J+
 1.00011\Delta(18AT+2304MT^2)J_0}{2}
 \le 0.00024232 J+0.00000051 J_0 .
$$
The [checker](check.py) bounds $3(V_*-5\times10^{-6})-S$ from below by $3\times10^{-7}J_0$. It uses 4700 closed cells of length 0.0001 in $\xi$, enclosing $\Sigma$ by iterating outward bounds on the exponential. It uses $\bar D\ge f^{2/3}\int G^{2/3}dv/2$ with a 20,000-cell lower sum. Before full power $0.10-s\ge0.05-\xi$ and $\sin(5\pi y)\ge10y$ on $[0,0.10]$, so $w\le1-100[0.05-\xi]_+^2$.

For fresh power, $W$ over one flight is at most $1.00026W(s)$ because $-(\log W)'\le6.4$. Hence $r(F-F_-)/W\le r\Delta(1.00026)114<0.0037$, with zero extension before entry. Using $R_-\ge rF_-$,
$$
 \frac{P_{\rm fresh}}{W}
 \le \frac{w}{G'}+0.0037+
 \max\left\{T(a^2+A/2)\frac{[F']_+}{W},\quad
 Ta^2\frac{[F']_+}{W}+MT^2\frac{(H')^2}{W}\right\}.
$$
The material law gives $U/\Sigma\ge1-0.24(1-w)-0.00281$ since $K(g-8\Sigma)<0.24$ during launch and below 0.336 throughout, $\bar D<0.0071$ and $S/J_0\le0.00024283$. Using $(1-X)^{5/2}\ge1-2.5X$ and the two derivative bounds, it suffices to compare affine functions at $w=0,1$. Both regions satisfy
$$
 P_{\rm fresh}<0.452\cdot800(U/\Sigma_r)^{5/2}
$$
per branch per $dq$. The [earlier frequency count](../../HDBLAST_POSITIVE_TRACKING_20261227/capacity/capacity.md) gives over 0.4745 in these units for each disjoint thermal band. That comparison concerns power only. Replacing the deterministic fresh amplitudes by independent thermal inputs would change the interference and the field stored in the line.

Run `python3 -IB check.py` with the Python standard library. The assertions use rational arithmetic and integer root bounds. Printed decimals are for orientation.

# How far can the field climb with a very short wave present?

**With just the specified short wave, the field cannot match either cold climb in the specified time and geometry.** Its first monotone displacement stays below **0.000848** by receiver time 0.011. The two archived cold displacements already exceed **0.00105** at times 0.0108334 and 0.0109366. A crest at 0.0012 by that deadline is also excluded. Slower climbs, motion after a reversal and departures from the geometry bounds remain open.

This is a conditional analytic follow-up to the [plan](plan.md). We chose the high harmonic and numerical proof thresholds during the derivation. There is no numerical integration at this harmonic. The comparison uses the two stored cold endpoints only. No claim about the intervening trajectories follows from checking endpoints.

## Model and hypotheses

Use the same spatially averaged classical wave equations as [waves.py](waves.py). Primes denote conformal time $\eta$, with $d\eta=dt/a$. Dots denote receiver time $t$. Write $A=au=\phi'$. The coupling $B$ is the positive value in [the previous calculation](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_GAUGE_HEATING_20261212/vacuum.md) at $K=1000$, about $5.201356182\times10^9$. No thermal law is applied. Select a growing-helicity shell with

$$
n=\lfloor B/10\rfloor=520135618,\qquad k=n/B,\qquad .099<k<.1 .
$$

The two independent real quadratures in this shell obey

$$
X'=nY,\qquad Y'=B(A-k)X,\qquad
E=\tfrac12(|X|^2+|Y|^2)=a^4 r_n.
$$

Here $X,Y$ are two-vectors. Initially $X=(\sqrt{E_0},0)$ and $Y=(0,\sqrt{E_0})$ with $E_0=a_i^4\,10^{-60}$. This tiny classical disturbance is a hypothesis. It is neither quantum vacuum subtraction nor a thermal population. The results require no screening, no scattering and no damping in this shell. In particular a passive drain could destroy conservation of the quadrature determinant, so the argument below would need replacement.

Start at $\phi=u=0$. Consider a regular first climb, up to any time at or before its first reversal, crest or $t=.011$, with

$$
0\le u,\quad 0\le\phi\le.0012,\quad
4.69\le a\le4.71,\quad -.02\le H\le0,\quad \mu\ge0 .
$$

These are hypotheses on the actual coupled solution. On this interval the Friedmann constraint and $e=V+u^2/2+r$, where $r$ sums wave densities, give

$$
e(2+e)\le H^2+a^{-2},\qquad 0\le e<.026,\quad
A<1.075,\quad E<13,\quad S=\int dt/a<.002346 .
$$

The receiver law has $F=j^2$, $L_{\rm out}=(j-bu)^2$, $G=2bj-b^2u-V_\phi$ and

$$
\dot u=G-3Hu-B\sum_s\lambda_s X_s\cdot Y_s/a^4,\qquad
\dot H=a^{-2}-2\mu/a^4-(1+e)(3u^2+4r)-F-L_{\rm out}
$$

for helicities $\lambda_s=\pm1$. It follows without prescribing the incident or reflected waveforms that

$$
I=\int(F+L_{\rm out})\,dt\ \le .011/4.69^2+.02<.02051 .
$$

The next two sections permit additional freely evolving shells at the same coupling with nonnegative energy. The selected shell must retain its own stated seed and equations.

## One interval of fast rolling must be short

For any $m>k$, every interval with $A>m$ has conformal length at most

$$
d_m=\frac{\operatorname{acosh}(13/E_0)}{\sqrt{n(Bm-n)}}
<\frac{136}{B\sqrt{k(m-k)}} .
$$

To see this, let $U$ be the transfer matrix in coordinates $(X,Y)$ for one quadrature from the initial time to a given instant. Its determinant is one by the traceless linear generator on the realized path. Its singular values are $\exp(\pm s)$, $s\ge0$. Equal initial quadratures give $E=E_0\cosh(2s)$. The transfer over any subinterval with endpoints 1 and 2 has norm at most $\exp(s_1+s_2)\le\exp[\operatorname{acosh}(13/E_0)]$.

Conversely $X''=n(BA-n)X$ there. For $\beta=\sqrt{n(Bm-n)}$ the test solution with initial $(X,Y)=(1,\beta/n)$ stays positive and grows at least as fast in both components as its initial vector times $\exp(\beta\Delta\eta)$. This follows by integrating the nonnegative source $nB(A-m)X$ against the positive Green function of $\partial_\eta^2-\beta^2$. The resulting lower bound on the transfer norm proves the claim. The test vector probes the linear operator along the *same* realized path. It is unnecessary to assume the drive is insensitive to changing the physical initial data.

## A necessary energy cost even with other shells present

For an absolutely continuous $A$ starting at zero, every connected component of $A>m$ starts at $m$. Its peak excess is bounded by the integrated positive derivative there. Thus

$$
\phi_f\le mS+d_m\int_{A>m}(A')_+\,d\eta
\le mS+\tfrac12d_m[\mathrm{TV}(A)+|A_f|].
$$

At $m=.2$, $d_m<2.64\times10^{-7}$. Imposing the earlier uniform test's variation limit of 1.48 would give $\phi_f<.000470$. Conversely $\phi_f\ge.001$ requires $\mathrm{TV}(A)+|A_f|>4020$. This requirement comes from the short wave and cannot be assumed for a different model.

There is also a bound without any input on variation. On $A>m$ one has $V_\phi\ge0$ and $u(2bj-b^2u)=F-L_{\rm out}\le F$. The external positive rise satisfies

$$
J_+=\int_{A>m}[a^2(G-2Hu)]_+\,d\eta
\le (4.71)^2 I/m+2(.02)(1.075)(.011)<2.3 .
$$

Since $|\sum_s\lambda_s X_s\cdot Y_s|\le a^4r$, the integral of $(A')_+$ there is at most $J_++B\int a^2r\,d\eta$. Consequently any climb to $\phi_f\ge.001$ under these hypotheses requires

$$
\frac1S\int r\,d\eta\ \ge\
\frac{(.001-mS)/d_m-J_+}{B(4.71)^2S}
>7.4\times10^{-6}.
$$

This is a **necessary mean wave density** during the climb. It does not imply that the climb occurs, that the energy persists to the cut or that heat is produced.

## Stronger obstruction with the single chosen shell

Now take only this shell. Define its positive helicity contribution $h$, the scalar plus helicity momentum $M$, conformal kinetic plus wave energy $T$ and combination $P$ by

$$
h=\frac{|X|^2}{2k},\qquad M=a^2 A+h,\qquad
T=\tfrac12 a^2 A^2+E,\qquad
P=T-kM=\tfrac12 a^2 A(A-2k)+\tfrac12 |Y|^2 .
$$

The potentially rapid exchange cancels exactly in both

$$
\dot M=a^3G,\qquad \dot T=a^4(uG-Hu^2).
$$

The archived port satisfies $0<b\le95(0.1^2)^{-0.1}<151$. On the first climb $0\le V_\phi\le15.9$, and $\int uV_\phi\,dt\le.01272$. Use $2bj-b^2u=b[j+(j-bu)]$, Cauchy–Schwarz and the flux limit to get

$$
\begin{aligned}
\mathrm{TV}(M)&\le4.71^3[151\sqrt{2(.011)I}+15.9(.011)]<354,\\
\mathrm{TV}(T)&\le4.71^4[I+.01272+.02(2)(.026)(.011)]<16.4,\\
\mathrm{TV}(P)&\le\mathrm{TV}(T)+k\,\mathrm{TV}(M)<51.8 .
\end{aligned}
$$

**Counting the intervals that matter.** Consider the open set $M>4.2,\ P>.12$. Every point with $A>.30$ lies inside it, since there $M>4.69^2(.30)$ and $P>4.69^2(.30)(.30-.20)/2$. Initially $M<4.2$. Each connected component reaching $A>.30$ must rise from at least one threshold at its left edge. Charging that rise to the corresponding variation on the component bounds the number of such components by

$$
\frac{354}{4.69^2(.30)-4.2}
+\frac{51.8}{4.69^2(.30)(.30-.20)/2-.12}<400.
$$

**Bounding the duration of each component.** Write $z=\sqrt h$. Since $\det(X,Y)=E_0>0$, $X$ cannot vanish. Also $k h\le E<13$, giving $0<z<11.5$. The determinant identity and the second-order equation for $X$ imply

$$
(z')^2=Bn\left(\frac{|Y|^2}{2}-\frac{E_0^2}{4k h}\right),\qquad
z''=Bn\left((A-k)z+\frac{E_0^2}{4k z^3}\right).
$$

Within the component, when $0\le A\le.14$, $h=M-a^2A>1$ and $|Y|^2/2\ge P>.12$. Hence $|z'|>.34\sqrt{Bn}$. It follows that whenever $|z'|\le.34\sqrt{Bn}$, one must have $A>.14$ and $z''>0$. The derivative can traverse that closed band only upwards. Its time in the band is therefore a single interval, possibly empty, of length at most $d_{.14}<4.2\times10^{-7}$. Outside the band there is at most one fast decreasing and one fast increasing segment. Their combined length is less than $2(11.5)/(.34\sqrt{Bn})<4.2\times10^{-8}$.

**Combining the bounds.** Everywhere outside the counted components $A\le.30$. Inside them use $A<1.075$. Therefore

$$
\phi_f=\int A\,d\eta
<.30(.002346)+(1.075-.30)(400)(4.2\times10^{-7}+4.2\times10^{-8})
=.00084702 .
$$

This rules out matching the fast cold climb inside the stated box. It does not establish a reversal, a result for general non-Abelian fields, or a fate for the shell.

## Reproduction

Run `python -I -B short_waves.py` from this directory. The script checks rounded inequalities with exact fractions and a positive Taylor lower bound on $\exp(136)$. It checks $B$ from the stated constants using $3.1415926535<\pi<3.1415926536$, then cross-checks the archived coupling and cold cut values. These are arithmetic checks. The analytic proof and the assumed geometry are separate.

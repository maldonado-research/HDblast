# Local power, pressure and entropy with delayed steering

[Study](README.md) · [Exact arithmetic](source.py) · [Gradual launch](../HDBLAST_THERMAL_BANDS_20261226/launch.md) · [Earlier loss test](../HDBLAST_THERMAL_BANDS_20261226/loss.md)

**Rounding the edges and broadening the support by 25% in $q=\sin^3\theta$ allows a uniform 12% reduction of available power. At 12.5% the prescribed angular distribution fails.** These bounds hold for every response time and $0\le\delta\le0.005$. They test the source through emitter age 0.8 independently of the receiver simulation.

Model a fractional reduction $L$ by making the same fraction of independent thermal ports unavailable at every angle and frequency, with no change to temperature, pressure, or the power demanded. For discrete harmonics this means a common scaling of multiplicities, for example keeping whole multiplets of a subset of identical fields. Actual dissipation, reflection into the gap, and heating by a physical filter would require separate balances.

## Direction and support

Write the command as $\delta h(s)$ in proper time $s$. The [pulse](../HDBLAST_THERMAL_BANDS_20261226/method.md) starts at 0.52. Its falling edge is $\sin^4(\pi(0.697-s)/0.124)$ on $0.635\le s\le0.697$, steeper than the opening edge. The response satisfies $\tau a'+a=\delta h$, with $a=0$ before launch. For $\tau>0$,
$$
 a(s)=\delta\int_0^\infty e^{-v} h(s-\tau v)\,dv .
$$
The $\tau=0$ case follows by direct substitution. In fact the proof works with any fixed nonnegative causal averaging measure of mass at most one, including a pure delay. Averaging the command and its derivative gives
$$
 0\le a\le\delta,\qquad
 |a'|\le\delta\frac{3\sqrt3}{4}\frac{\pi}{0.124}<0.165.
$$

Use uniform energy weights in $u\in[0,1]$ at emission. For $0\le\beta\le1/8$ define
$$
 G(u)=u+\beta\big[u^{1/3}+1-(1-u)^{1/3}\big],\qquad
 q=10^{-8}+[a(2-a)]^{3/2}+fG(u).
$$
The support length is $f(1+2\beta)$ and the mean of $G$ is $1/2+\beta$. The density per $dq$ is $1/(fG')$. For $\beta>0$ it vanishes quadratically in distance from each edge. By convexity of $u^{-2/3}$ the smallest derivative occurs at the center,
$$
 G'(u)=1+\frac{\beta}{3}\big[u^{-2/3}+(1-u)^{-2/3}\big]
 \ \ge\ G'(1/2)=1+\frac{2^{5/3}}3\beta.
$$
At $\beta=1/8$ this minimum lies between 1.1322 and 1.1323. The center determines the maximum local demand in continuum units.

## Material and normal force

Use the same [thermal surface](../HDBLAST_THERMAL_BANDS_20261226/ports.md), with AdS length one, $e=1.8$, $A=\sqrt{1+e^2}$, $g=3A/e-e/A$, $\Sigma_0=(A-\sqrt{A^2-8/e^2})/(2e)$ and $\Sigma_{\rm ref}=0.10278215$. The launch fraction $w$ rises as $\sin^2(5\pi s)$ from zero to one through $s=0.1$, then stays at one. Set
$$
 \xi=\int_0^s w(t)\,dt,\quad \Sigma=\frac{g}{8+(g/\Sigma_0-8)\exp(g\xi)},\quad
 b=A-2e\Sigma,\quad J_0=\Sigma(g-8\Sigma),\quad J=wJ_0=-\Sigma',
$$
$$
 f=\frac{1.01J_0}{800(\Sigma/\Sigma_{\rm ref})^{5/2}},\qquad
 D(q)=1-\sqrt{1-q^{2/3}},\quad d=\int_0^1D(q)\,du,\quad C=1-d .
$$
The outgoing normal pressure is $JC$. With $\chi_s=e(g-8\Sigma)/(6b)$ the stationary junction fixes the store $V=\Sigma\chi_s(1-wC)$, material energy $U=\Sigma-V$ and surface pressure $p_e=\Sigma-2V$. The value at launch joins the stationary vacuum smoothly since $w=w'=0$.

Both $\chi_s$ and $f$ increase with effective age since $2eg<8A$ and $f'/f=w(3g/2-4\Sigma)$. At $\xi\le0.75$,
$$
 0.064<\Sigma<0.203,\quad b>1.33,\quad J_0<0.205,\quad
 f<0.000532,\quad \chi_s<0.336.
$$
Use $D''<0$ where $q^{2/3}<1/2$. The outer edge is below $10^{-8}+0.001+5f/4$, so $D<0.0071$. Jensen's inequality applied to $D$ at the mean gives the sharper $d<0.0061$ since the mean $q$ is below $10^{-8}+0.001+5f/8$. Moving the edge contributes at most $|a'|$ to $|d'|$ by concavity and $D([a(2-a)]^{3/2})=a$. At $a=0$ use continuity. For width changes use $q\ge fG$, $D'(q)=1/(3q^{1/3}(1-D))$ and Jensen's inequality for $G^{2/3}$. This gives
$$
 |d'|\le |a'|+\frac{(f'/f)(5f/8)^{2/3}}{3(1-0.0071)}
 <|a'|+0.0063<0.172 .
$$

During turn-on $\Sigma>0.192$ and $\chi_s<0.24$. Later $V/\Sigma=\chi_s d<0.336(0.0061)$. Hence $U>0.76\Sigma$ and $|p_e|\le\Sigma$. With $Z=16\Sigma-g-2eJ_0/b$,
$$
 V'=\frac{eJ_0}{6b}\big[wZ(1-wC)-w'C+wd'\big],\qquad p_e'=-J-2V'.
$$
During turn-on $|Z|<0.70$, $0\le w'\le5\pi$ and $a'=0$, giving $|p_e'|<1.73$ and $V'/J<0.16$ when $J>0$. For $0<w<1/2$, $w'/w=10\pi\cot(5\pi s)>30$, so $V'<0$. After turn-on use $|Z|\le 2.56+2eJ_0/b$ with $|d'|<0.0063$ before 0.52 and $b>1.66$ from 0.52 onward. Thus $|V'/J|<0.036$ and $|p_e'|<0.220$ throughout full launch. The pressure rate stays below the limit of two.

## Capacity at each angle

Per unit $dq$ use the full continuum power $800(U/\Sigma_{\rm ref})^{5/2}$ as the unit of current. The fraction needed is
$$
 \eta(u)=\frac{w}{1.01\,G'(u)[1-\chi_s(1-wC)]^{5/2}}.
$$
During turn-on, at fixed state and band the dependence on $w$ is increasing because $1-\chi_s-3\chi_s wC/2>0$. Thus the full-launch expression with $w=1$ bounds demand throughout.

Use [the shifted spherical source](../HDBLAST_THERMAL_BANDS_20261226/shift.md), with $R_{\rm AdS}T_{\rm ref}=10^6$ and continuous normal frequencies. Then $eR_{\rm AdS}T=e\,10^6\sqrt{U/\Sigma_{\rm ref}}>10^6$ and $W=eR_{\rm AdS}Tq^{1/3}>2000$. The continuum hemisphere stays below 4350. The discrete multiplier is below $1+10^{-5}$ even before port removal, keeping the total below 4484. The [retained harmonics](../HDBLAST_THERMAL_BANDS_20261226/modes.md) provide at least $0.9994(1-L)$ of the continuum unit per $dq$.

* At $\beta=1/8$, $\eta<0.879<0.88(0.9994)$. This covers $L\le0.12$.
* At every $\beta\in[0,1/8]$, $\eta<0.996$, enough at zero loss. At $L=0.10$ all $\beta\in[0.101,0.125]$ pass the power test.

For an upper limit on tolerable loss, take $s=0.60$ so $\xi=0.55$, $\chi_s>0.31$ and $f>0.00026$. Dropping the positive offset and steering can only lower $d$. The chord of $D$ on $[0,(1+2\beta)f]$ gives
$$
 d\ge \tfrac12 D((1+2\beta)f)\ge \tfrac14 [(1+2\beta)f]^{2/3}.
$$
At $\beta=1/8$ this gives $d>0.00118$ and $\eta(1/2)>0.8752$. At the center $W>50000$ even for $\beta=0$. Write $k=1/50000$. The [sum over all nonradial degrees](../HDBLAST_THERMAL_BANDS_20261226/loss.md) bounds their power at that angle relative to the continuum by
$$
 1+\frac{24k+4k(8+6k)+6k^2(3+2k)+5k^3(2+k)}{24}.
$$
The monopole lies outside the support. Multiplying this upper bound by 0.875 gives less than 0.8752. Thus **12.5% loss fails even with all frequencies**. The inequalities are strict on a neighborhood of the center by continuity of the bounds. Likewise at $L=0.10$, using $d>0.001$ and $G'(1/2)\le1+1.0584(0.095)$ excludes all $\beta\le0.095$. Neither comparison assumes that the remaining intermediate settings have a sharp monotone threshold.

## Entropy near the edges

Keep the [local entropy convention](../HDBLAST_JOINT_EMISSION_20261219/modes.md). Independent equilibrium inputs meet external vacuum. Fully passed low-frequency ports preferentially remove entropy from the material. The continuum low-frequency prefix has temperature-weighted entropy per energy at least $5/4$. In the spherical count use a lowest-frequency prefix of the retained degrees plus at most one partially transmitting degree per angle. Each full prefix has excess over unity greater than 0.237. For a partially transmitting degree let $m=(\exp x-1)^{-1}$ be the occupation and $t$ the transmitted fraction. The locally removed entropy per copy satisfies
$$
 S(m)-S((1-t)m)\ge tmx,\qquad S(m)=(1+m)\log(1+m)-m\log m ,
$$
by concavity and $S'(m)=x$. Its excess is nonnegative, even accounting for correlations with the returning port.

At a soft edge the local demand can be arbitrarily small. To control the partial contribution, integrate over the support. In the [harmonic normalization](../HDBLAST_THERMAL_BANDS_20261226/modes.md) with $I_4=24\zeta(5)$, each partial degree carries less than 0.0121 per $dq$ before port removal. For $w\ge1/2$, total demand satisfies
$$
 \int I_4\eta\,dq=\frac{I_4wf}{1.01[1-\chi_s(1-wC)]^{5/2}}>11f .
$$
All partial degrees together carry less than $0.0121(5f/4)$. Consequently the available local entropy ratio integrated over directions satisfies
$$
 C_{\rm loc}-1>0.237\left(1-\frac{0.0121(5/4)}{11}\right)>0.236 .
$$
This covers the required excess $V'/J$ with room for additional entropy production. At $0<w<1/2$ nonnegative excess suffices since $V'<0$. At zero power all ports close.

Run **python3 -IB source.py**. The checker bounds square roots by squaring rational endpoints. For exponentials of arguments below two it uses the degree-20 Taylor sum with at most twice the next term as remainder. It checks the inherited harmonic estimates and the inequalities above. The proof assumes a controllable store, local equilibrium and ideal spectral selection. Delaying the direction command does not model a causal wave filter for each degree or establish thermalization at the receiver.

# A pressure bound on resonator loading

[Study](README.md) · [Rational certificate](resonator.py) · [Independent calculation](numerical/check.md) · [Earlier pressure law](../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md)

The earlier energy calculation asked how much radiation a two-branch exponential store must hold to emit power $J$. A resonator has another job. It must also admit the incident wave. If the empty device reflects, admitting energy requires radiation from inside to cancel part of that reflection. The pressure of the energy supporting this cancellation counts even for perfect phase alignment.

## Wave and source assumptions

Use proper age $s$ at the stationary emitter, unit anti-de Sitter radius and $c=\hbar=k_B=1$. All powers and inventories are mean quantities per proper area. Work on $I=[s_0,s_0+.004]$ with $s_0=.10001$. The launch is at full power and steering has yet to begin. Require the earlier outgoing current $J$ and normal stress, including the option of the [causal average](../HDBLAST_POSITIVE_TRACKING_20261227/smooth/smooth.md) with any width up to $10^{-5}$. A constant fraction $p$ goes out via the slow branch. The earlier equal outputs give $p=1/2$.

* Write $X=\|x\|^2$ for incident hot power. The empty scattering background returns the entire input locally, with amplitude $x$ in a rotated basis. There is no direct output toward the wall. The net returning power is $R_b=\|x+l\|^2$ with $L=\|l\|^2$ the power that the resonant state alone would send into these return channels. Use mean-square norms, summing all ports. There is no incident signal from the exterior or uncounted noise supply.
* Freeze the controls at each instant. Let $B_i$ be stored energy and $T_i=\tau,2\tau$ the **energy** lifetimes. Require that the output and return powers of the freely decaying state satisfy $J_i+L_i\le B_i/T_i$, with orthogonal branches and additive powers. In a lossless store equality holds. The proof only needs
$$
 B\ \ge\ \tau[(1+p)J+L],\qquad B=B_1+B_2 .
$$
Indeed $L_1+2L_2\ge L$. A pair of pole positions alone cannot establish this inequality in a system with interfering branches.
* With $W$ the signed drive power transferred to the radiation and $A_b\ge0$ any additional sink, take $B'=X-R_b-J+W-A_b$. Count the thermal returns locally. Any other supply, including an active frequency converter, must appear in the balance. Take $W\le0$ for the passive test. The driven bound is a requirement on transfer into this subsystem, with the same stress budget and no additional gravitating external source.

A concrete member of this class has state $z$, $\dot z=(i\nu-1/(2T))z+\sqrt{\gamma_b}x$, $l=-\sqrt{\gamma_b}z$, outgoing amplitude $\sqrt{\gamma_f}z$, and $\gamma_b+\gamma_f=1/T$. Differentiating $|z|^2$ gives the balance above with $W=A_b=0$ in energy-normalized coupled-mode theory. At fixed detuning $\delta$ the transmitted fraction is $\gamma_b\gamma_f/[(1/(2T))^2+\delta^2]$. A vanishing backward coupling also removes the input drive. The proof allows time-dependent loading and grants arbitrary favorable phases. It does not assume the pulse is monochromatic.

## Two estimates from the early shell

Use $e=1.8$, $g=3\sqrt{1+e^2}/e-e/\sqrt{1+e^2}$, $j_0(\Sigma)=\Sigma(g-8\Sigma)$ and $K=e/[6(\sqrt{1+e^2}-2e\Sigma)]$. Here $\Sigma$ without brackets is the unsmoothed shell density. It solves $\Sigma'=-j_0$ after turn-on, with the explicit [initial solution](../HDBLAST_RADIATION_STORAGE_20261226/budget/budget.md). Brackets average the earlier states, with zero delay allowed. Then $J=\langle j_0\rangle$, $J'>0$ on $I$. Write $d$ for the unsmoothed target mean of $1-\sqrt{1-q^{2/3}}$ in $q=\sin^3\theta$. Through this interval the corrected beam matches the target exactly before averaging.

For materials with pressures $U,-V,B/3$ and energies $U,V,B$, the junction sets $V=V_*-B/3$. The fixed reserve is $R=5\,10^{-6}$. Hence
$$
 B\le3(V_*-R),\quad
 V_*=K(\langle\Sigma\rangle)
 \left[\langle j_0d\rangle+8\,\mathrm{Var}(\Sigma)\right].
$$
The variance comes from evaluating $j_0$ at the averaged density. The [arithmetic](resonator.py) imports the earlier integer angular quadrature, bounds $K$ above by its value at .10 and $d,J$ by their values at the last unsmoothed age, and uses $\mathrm{Var}(\Sigma)\le(.205\,10^{-5})^2$. The width and $d$ increase on this interval. This gives
$$
 B(s_0)/J(s_0)<P_0=.0002435,\qquad
 B/J<P_1=.0002439\quad(s_0\le s\le s_0+.0005).
$$

Assume the hot inlet is limited to the entire instantaneous cone $q\le Q=10^{-8}+1.25 f(s)$, even granting every frequency and directions below the inner edge. Here $f=1.01 j_0/[800(\Sigma/.10278215)^{5/2}]$. At each age grant the full [thermal port power](../HDBLAST_THERMAL_BANDS_20261226/modes.md) at temperature $\Theta=10^6\sqrt{\Sigma/.10278215}$. This overestimates the material temperature since $\langle\Sigma\rangle-\Sigma\le .205\,10^{-5}<R$. The instantaneous cap is an assumption on available incident flux. Redirecting power from outside the cone or supplying additional prepared channels would change it.

For $x=\omega/\Theta$ and $w=e\Theta Q^{1/3}>70000$, the number of channels per scalar species up to that frequency inside the cone is bounded by $(wx+2)^3/3$. Indeed $n\le\sqrt{1+w^2x^2}\le wx+1$ and the multiplicities sum as $\sum n^2$. Integrate this bound against $x/(\exp x-1)$. Relative to the continuum cone, the excess is at most
$$
 (6I_3/w+12I_2/w^2+8I_1/w^3)/I_4,\qquad I_j=j!\,\zeta(j+1).
$$
Use $I_4>24.88$, $I_3<6.5$, $I_2<3$, $I_1<2$, $f>.00005$ and $J\ge j_0(s)(1-.70\,10^{-5})$. Thus
$$
 X/J\ \le\ C=1.264 .
$$
The supply bound includes unused power. Adding the return as a second fresh hot input would count the same energy twice.

## Loading costs energy even with the best interference

By Cauchy–Schwarz and Young's inequality for any $a>1$,
$$
 B'\le 2\sqrt{XL}-L-J+W\le(a-1)L+X/a-J+W.
$$
Set $u=B-\tau(1+p)J$. It is nonnegative and $L\le u/\tau$. Since $J'\ge0$,
$$
 u'\le (a-1)u/\tau-(1-C/a)J+W .
$$
Let $D=.004$ and assume $W\le\lambda J$ throughout $I$. Multiply by $\exp[-(a-1)(s-s_0)/\tau]$, integrate and use $u(s_0+D)\ge0$. For $1-C/a-\lambda>0$ this forces
$$
 \frac{u(s_0)}{\tau J(s_0)}\ge
 \frac{1-C/a-\lambda}{a-1}
 \left(1-e^{-(a-1)D/\tau}\right).
$$
The bound grants arbitrary initial loading compatible with the pressure. Steady state is unnecessary.

For equal branches the pressure alone forces $\tau<.000163$. Use $a=1.84$, $\lambda=0$. The exponential is below $10^{-8}$, forcing more than $0.3726\,\tau J$ of extra stored energy at $s_0$. Thus **$\tau<0.0001301$ is necessary**. This is a one-sided exclusion. Smaller lifetimes still need a design. In the long-interval limit maximizing the bound over $a$ gives $(\sqrt C-\sqrt{C-1})^2$, the small solution of $1+z=2\sqrt{Cz}$.

At $\tau=.00016$, two ways of changing the problem are measurable. Keeping the stress, lifetime and supply cap would require a constant slow fraction $p<.15$. Keeping equal outputs and the same $J$, density history, reserve and inlet cap would instead need an increase at $s_0$ of more than $0.000085$ in mean cosine deficit, since $K<.22$. Neither change guarantees feasibility.

## Net work versus peak work

With equal branches the necessary peak ratio follows by solving the weighted inequality for $\lambda$. For $a\ge1.84$ and the tested lifetimes it exceeds
$$
 1-C/a-\frac{a-1}{1-10^{-8}}\left(\frac{P_0}{\tau}-1.5\right).
$$

| $\tau$ | $a$ | Required peak drive relative to outgoing power |
|---:|---:|---:|
| 0.00014 | 2.3 | above 13.9% |
| 0.00015 | 3.2 | above 33.3% |
| 0.00016 | 7.6 | above 68.9% |

The net requirement accounts for drive energy recovered later **within** $[s_0,s_0+h]$, $h=.0005$. At $\tau=.00016$ set $z=P_1/\tau-1.5=.024375$. Then $L/J<z<C$ and $2\sqrt{Cz}-z$ is increasing here. Integrating the first energy inequality, using $B(s_0+h)\ge1.5\tau J(s_0+h)$ and $J$ increasing, gives
$$
 \frac{\int W\,ds}{\int J\,ds}>
 1+z-2\sqrt{Cz}-\frac{P_0-1.5\tau}{h}>0.666.
$$
This is signed work on the radiation during a specified interval. It need not equal the energy drawn from an external battery or the whole-pulse cost. A proposed internal drive must specify its energy, entropy and stress.

## A separate mode count at the shorter setting

For this test assume linear, energy-contractive loading of an initially empty resonator, independently for each harmonic degree, with no auxiliary hot or coherent supply. Impose a bound on the incident temporal covariance over **the full loading history** through $s_0$. In energy-normalized complex channels with measure $d\omega/(2\pi)$ take its operator norm for each $n$ at most
$$
 \Theta_m b\left(\sqrt{n^2-1}/w_m\right),\quad
 b(x)=x/(\exp x-1),\quad \Theta_m=1.41\,10^6,\quad
 w_m=e\Theta_m Q(s_0)^{1/3}.
$$
This follows for independent stationary thermal inputs in the early cone at $\Theta_m$ followed by contractive gates preserving $n$. The cone threshold is the minimum allowed $\omega$ at each degree and $b$ decreases. A set of instantaneous temperature estimates alone does not imply this covariance bound.

For any deterministic incident wave, stored energy at $s_0$ cannot exceed incident fluence. The corresponding linear map into the state space has operator norm at most one. The output covariance therefore obeys the same norm bound, and its trace is at most the dimension times that bound. If a uniform cap of $M$ complex stored amplitudes per harmonic copy and species covers both branches together, the stored energy satisfies
$$
 B\le \frac{6\pi\,800}{e^3(10^6)^5I_4} M\Theta_m
 \sum_{n\ge2} n^2 b(\sqrt{n^2-1}/w_m).
$$
The prefactor already incorporates the species normalization. To recover it, integrate the continuum count $(e\omega)^3/3$ times $\omega/(\exp(\omega/\Theta)-1)$ against $d\omega/(2\pi)$ and match the full hemisphere power $800(\Theta/10^6)^5$.

For a direct upper sum integrate $(y+2)^2 b(y/w_m)$ over $y\in[n-2,n-1]$ for each $n$. This gives the bound $w_m^3(I_3+4 I_2/w_m+4 I_1/w_m^2)$, with an optional harmless padding of $8/3$. Consequently $B/J<5.11\,10^{-6}M$. At $\tau=.00010$ the loading bound forces $B/J>.00018726$, so **$M\ge37$**. This excludes a uniform cap of 36. It does not require every harmonic to contain 37 states, or show 37 suffice. Modes with access to wider illumination or angular conversion require a different count.

## How much direct transmission would change the test?

The reflecting background matters. A small direct path still leaves a quantitative obstruction at $\tau=.00016$. Keep the earlier input cap, stress and two equal **net** outgoing powers. Grant a lossless, memoryless background which now sends a direct field $d_i$ to each outgoing branch. Write $y_i$ for the total field in that branch, $\|y_i\|^2=J/2$, and $P=\sum_i\|d_i\|^2$. The prompt return alone has power $X-P$. Retain the frozen leakage bound for the resonant fields $y_i-d_i$ and $l$, and require $W\le0$. The ratio $P/J$ compares powers of the direct field alone and the total field. With interference it need not be a fraction of photons taking one path.

Assume $P\le rJ$ throughout $I$. For every $\mu>0$ and $w=1,2$, completing a square gives
$$
 w\|y-d\|^2+\mu\|d\|^2
 =\frac{w\mu}{w+\mu}\|y\|^2+(w+\mu)\left\|d-\frac{w}{w+\mu}y\right\|^2 .
$$
Thus $B\ge\tau(mJ+L)$ with
$$
 m=\frac{\mu}{2(1+\mu)}+\frac{\mu}{2+\mu}-\mu r.
$$
If the direct and resonant fields have zero real cross term **within each output branch**, the powers add and one may instead take $m=1.5-2r$ by assigning the whole prompt saving to the slower branch.

The same energy estimate now gives
$$
 B'\le P+2\sqrt{(X-P)L}-L-J
 \le(a-1)L-[1-r-(C-r)/a]J .
$$
Use the earlier integrating factor on $u=B-\tau mJ$ for the positive $m$ and bracket below. The resulting lower bound on $B(s_0)/(\tau J(s_0))$ is
$$
 m+\frac{1-r-(C-r)/a}{a-1}\,(1-10^{-8}).
$$
Both rows exceed the pressure ceiling $P_0/\tau=1.521875$.

| Output condition | Trial upper limit $r$ | $\mu$ | $a$ | Required ratio exceeds |
|---|---:|---:|---:|---:|
| Arbitrary interference | 0.0135 | 11.83 | 1.85 | 1.52206 |
| Powers add in each branch | 0.138 | unused | 1.94 | 1.52356 |

At some point during the interval the prompt power must therefore exceed **1.35%** of simultaneous output, or **13.8%** under the stronger independence condition. These are necessary peak bounds. They say nothing about sufficiency, the average prompt share, or a source with a different delay or pressure law. A direct path can also change the residence response, which must be checked anew.

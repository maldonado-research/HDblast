# Can the central rays draw enough power?

[Study](README.md) · [Exact arithmetic](angular.py) · [Earlier launch pressure](../HDBLAST_RESONATOR_BUDGET_20261227/resonator.md) · [Angular prescription](../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md)

**Even with unlimited parallel resonators and arbitrary phases, the specified thermal supply at each angle cannot sustain the central part of the launch.** At the nominal setting the central directions must draw more than $0.000053 J_*$ from storage. Less than $0.000020 J_*$ is available for this draw. Here $J_*$ is the unsmoothed output power per area at source age 0.10. Times are in units of the anti-de Sitter radius with light speed one.

This conclusion concerns a family of single-pole rows with the same coupling to the hot port. It requires the earlier angular pattern in both branches, a stronger demand than matching total power and normal stress alone. Mixing different directions, changing the input coupling, or using additional storage can change the result.

## Row assumptions

At each direction $q=\sin^3\theta$, use any number of rows with mutually orthogonal output labels, or a contraction of those outputs separately within each direction and lifetime branch. Each row has an energy lifetime $T=w\tau$, where $w=1,2$ labels the branches and $\tau=0.00016$. Write $u=1/\sqrt5$ and $b=2u$. Use energy-normalized complex fields
$$
 T h'=(-1/2+iT\nu)h+u x,\qquad
 y=d(x-uh)+cbh,\qquad |d|^2+|c|^2=1,\qquad |d|^2\le z.
$$
The detuning $\nu$ is real. Grant arbitrary time dependence, phases and correlations, at no cost for changing the settings. Row powers are $X=\|x\|^2$, $Y=\|y\|^2$, $H=\|h\|^2$, and stored energy is $B=TH$. These can be mean squares. Powers and energies add over rows. A contraction cannot raise the measured $Y$. The input $X$ already sums everything reaching the rows, including any rerouted or recycled power.

The [earlier coherent rotation](../HDBLAST_RESONATOR_BUDGET_20261227/coherent/README.md) has $|d|^2=0.032$ at constant power. Its $|d|$ decreases as $m=1+TJ'/J$ increases from one, so $z=0.032$ includes that rotation throughout the increasing launch. This coefficient is measured against **incident power in each row**. A bound on total direct power divided by net output does not imply this row condition.

## A finite-time bound

Energy balance and a completed square give
$$
 \|x-uh\|^2=X-B'-0.8 H,\qquad
 H+2B'=0.8X-\|h-2ux\|^2 .
$$
For $z<p<1$, weighted Cauchy–Schwarz gives
$$
 Y\le p\|x-uh\|^2+kH,\qquad
 k=\frac{0.8(1-z)p}{p-z}.
$$
Indeed $|d|^2/p+0.8(1-|d|^2)/k\le1$, with equality at the cap. Put $a=k-0.8p>0$. Therefore
$$
 Y\le p(X-B')+aH,\qquad
 Y+(p+2a)B'\le(p+0.8a)X.
$$
At $z=0.032$, $p=4/15$, the second bound becomes $Y+1.6B'\le0.8X$. A stored field prepared before the interval can temporarily increase transmission.

Use the first bound again with a different choice in each branch,
$$
 p_w=z+\frac{0.8(1-z)}{2w+0.8},\qquad
 B'\le 2B/\tau+X-Y/p_w .
$$
The growth coefficient is now the same in both branches. Require half of the prescribed output at each angle in each branch, and define $L=(1/p_1+1/p_2)/2$. After summing over the rows and branches, for any fixed set $S$ of directions and duration $v$,
$$
 B_S(t)\ge\int_0^v e^{-2r/\tau}
 \left[L Y_S(t+r)-X_S(t+r)\right]dr.
$$
This follows by an integrating factor and nonnegative final inventory. It prevents concentrating the entire initial reserve into one favored group of angles.

## Thermal supply and required output

Use ages $s_0=0.10001$ through $s_2=0.10401$, and let $s_1=s_2-0.0005$. The unsmoothed full-power history begins at $s_*=0.10$. Allow a common positive causal average of unit mass over delays through $0.00001$, including no smoothing. For the unsmoothed history define
$$
 C(s)=800[\Sigma(s)/0.10278215]^{5/2},\quad
 j(s)=\Sigma(s)(g-8\Sigma(s)),\quad
 f(s)=1.01j(s)/C(s).
$$
Here $g=3\sqrt{1+1.8^2}/1.8-1.8/\sqrt{1+1.8^2}$ and $\Sigma'=-j$. A star indicates evaluation at $s_*$, so $J_*=j(s_*)$. The earlier launch estimates give $0<j'/j<0.70$, $0<f'/f<3.84$, and $0<-C'/C<6.4$ throughout this short segment. Thus $f_*/f>0.984$ and $C/C_*>0.974$. The [pressure bound](../HDBLAST_RESONATOR_BUDGET_20261227/resonator.md) at $s_0$ gives
$$
 B_{\rm all}(s_0)<0.0002435 J(s_0)<0.000244 J_*,
$$
where $J$ denotes net output after any smoothing. The proof allows arbitrary initial fields consistent with this one pressure limit.

Assume the available thermal input per $dq$ is at most $1.013 C(s)$ at each age. This grants every frequency at that direction at the gross temperature $10^6\sqrt{\Sigma/0.10278215}$. The [spherical harmonic count](../HDBLAST_THERMAL_BANDS_20261226/modes.md) bounds the multiplier by $25.2/I_4<1.013$, where $I_4=24\zeta(5)>24.88$. It applies here since $q\ge10^{-8}$ and temperature exceeds $680000$. The cap is an assumption about power incident on the rows at each age. A frequency-dependent device storing earlier energy upstream must account for that energy separately.

Write $\ell=10^{-8}$ and
$$
 G(v)=v+[v^{1/3}+1-(1-v)^{1/3}]/8,\qquad
 q=\ell+fG(v).
$$
Before steering the required unsmoothed output per $dq$ is $C(s)/(1.01G'(v))$ on this support. For smoothed output average this expression at the contributing ages, keeping $q$ fixed. Take the fixed sets
$$
 E=\ell+[0,1.25]f(s_2),\qquad
 A=\ell+[0.35,0.90]f_*,\qquad D=E\setminus A .
$$
The full target is supported in $E$. In $A$, $G(1/4)<0.341<0.35(0.984)$ and $G(3/4)>0.90$, so $1.1322<G'(v)<1.156$. Consequently
$$
 0.856 C(s)<Y(q,s)<0.875 C_*,\qquad q\in A .
$$
The lower bound survives averaging since $C$ decreases. Also $|A|C_*=0.5555J_*$.

## Central draw versus remaining storage

Integrate the row inequality on $A$ from $s_0$ to $s_1$. With $g_p=p+0.8a$ and $c_p=p+2a$, the required draw satisfies
$$
 B_A(s_0)-B_A(s_1)\ \ge\ N J_*,\qquad
 N=\frac{(0.856-1.013g_p)\,0.974\,(0.5555)(0.0035)}{c_p}.
$$

To bound the available draw, sample $D$ at $s_0+r$ and $A$ at $s_1+r$, with $0\le r\le0.0005$. These sets are disjoint in angle, so the combined thermal cap is at most $1.013 C_* |E|<1.30J_*$. The combined output is the early total with its central part replaced by the later central part. It exceeds
$$
 J_*[1-(0.875-0.856\cdot0.974)0.5555]>0.977J_*.
$$
Apply the integrating-factor bound to these two samples. Since $1-e^{-2(0.0005)/\tau}>0.998$,
$$
 B_D(s_0)+B_A(s_1)\ge \frac{0.998\tau}{2}(0.977L-1.30)J_*.
$$
Subtract this from the initial ceiling to obtain an upper bound $M J_*$ on the same central draw. The [rational check](angular.py) gives the following one-sided bounds.

| Row cap $z$ | $p$ | Necessary draw $N$ exceeds | Available draw $M$ below | Difference $N-M$ exceeds |
|---:|---:|---:|---:|---:|
| 0.032 | 4/15 | 0.000053 | 0.000020 | 0.000034 |
| 0.040 | 3/10 | 0.000033 | 0.000029 | 0.000005 |

The differences are calculated before rounding. Neither bank can produce the launch under the local input cap.

## How much redistribution would be needed?

Allow excess incident power $Z(q,s)=[X(q,s)-1.013C(s)]_+$. In the central draw test it enters with weight $g_p/c_p<1$ on $A$ from $s_0$ to $s_1$. In the remaining-storage test it enters with weight at most one on $D$ from $s_0$ to $s_0+0.0005$ and on $A$ from $s_1$ to $s_2$. These portions do not overlap except on boundaries of zero measure. Thus
$$
 \int_{s_0}^{s_2}\int_E Z(q,s)\,dq\,ds\ \ge\ (N-M)J_* .
$$
At the nominal cap this exceeds **0.84% of the energy emitted during the interval**, since the latter is below $0.004012J_*$. Excess at one angle could come from unused modes at another. This bound does not require new external energy. It assumes that direction labels are preserved within the rows and that the two prescribed angular outputs remain fixed. It leaves open a different angular profile with the same normal stress, a coherent recombination that changes how return channels are counted, and more general resonators with coupled internal states.

## How large a frequency shift would help?

Consider a specific extra step before the resonators. Give a converter all incident thermal modes in $E$ with the same local cap, including frequencies outside the selected bands. Assume instantaneous redistribution at fixed spherical harmonic degree, no storage, no additional beam, and at most one outgoing quantum for each incident quantum. Allow any assignment of the incident occupations and grant the required work without charging it to the shell. Only the frequency shift may change a ray's direction label. A coherent pulse assembled from a longer history falls outside this test.

Suppose both $\omega_{\rm out}/\omega_{\rm in}$ and its inverse are at most $F=1.004$. The output energy of any group is at most $F$ times its contributing input energy. At fixed degree the angular formula gives
$$
 q_{\rm in}=q_{\rm out}(\omega_{\rm out}/\omega_{\rm in})^3 .
$$
In units of $f_*$ the endpoints of $A$ are $\ell/f_*+0.35$ and $\ell/f_*+0.90$. Use the upper bounds $a=0.3502,b=0.9002$ since $f_*>0.00005$. For $A$ the newly accessible input width in these units is at most $b(F^3-1)+a(1-F^{-3})$ by expanding both endpoints. For $D$ only the two ends facing $A$ can expand inside $E$. Their corresponding bound is $a(F^3-1)+b(1-F^{-3})$. Denote these bounds by $e_A,e_D$.

Relative to the original **integrated** incident caps for either set, the possible increase in units of $J_*$ is bounded by
$$
 \Delta_S=1.013(1.01)[(F-1)w_S+Fe_S],\quad
 w_A=0.55,\qquad w_D=1.25/0.984-0.55 .
$$
This grants the maximum increase independently in both sets. At $z=0.032$, the central draw uses weight $g_p/c_p=1/2$, and each endpoint kernel integrates to less than $\tau/2$. The maximum reduction of the gap is therefore
$$
 0.0035\Delta_A/2+\tau(\Delta_A+\Delta_D)/2
 <0.000034 < N-M .
$$
**A factor of 1.004 in either direction is insufficient.** A successful converter in this class would have to exceed that factor somewhere. This lower bound on the largest shift gives no sufficient design or minimum net work. Importing outside the cone, changing angular degree or using a reservoir changes the test.

# Weak thermal friction cannot produce a turn on these cuts

**Result.** For either input box below, every kinetic seed fraction $0\le\delta\le0.01$ and every $0\le K(t)\le10$ exclude a later return to expansion under the stated dynamics. The conclusion includes the cold branch. It also covers any formal delayed onset of the same thermal law. This is a continuous range of coefficients and seeds, conditional on the initial data.

The reason is that the field retains too much speed after crossing the barrier. Its kinetic contribution drives the time derivative of the expansion rate negative before the shell can stop shrinking.

## Inputs and assumptions

Use the [post-cut equations](plasma.py), with no further incoming power, the given port $b$, nonnegative radiation, and $\gamma=K(t)r^{3/4}$. The shell is regular through every interval considered. A subscript $i$ denotes the cut after the seed transfer. Require $0<a_i\le4.70$, $\mu_i\ge9.42$, $H_i\le-0.0135$, and the junction constraint. Let $v$ be the positive scalar speed before the transfer. Set $u_i=\sqrt{1-\delta}\,v$ and $r_i=\delta v^2/2$.

| Mixture | Lower bound on $\phi_i$ | Lower bound on $v$ |
|---|---:|---:|
| 0 | 0.0010512 | 0.04000 |
| 1 | 0.0010535 | 0.03885 |

In both boxes $\phi_i<0.0012$ and $v\le0.04001$. The script [weak.py](weak.py) checks the inequalities using rational arithmetic. Calling `verify([tail0,tail1])` also checks these inputs on the two serialized cuts with either projection. Errors in the continuum limit of the incident pulse are outside this proof.

## Bounds before a possible turn

By the [radius and density tests](model.md#proper-time-after-the-cut), reaching $a^2\le 2\mu$ or $C_b=e(2+e)-1/(4\mu)>0$ while contracting excludes any subsequent turn. Therefore we need only consider contraction before either exclusion, with $a^2>2\mu$ and $C_b\le0$. Here $\mu\ge\mu_i$ and $a\le a_i$. The junction constraint gives

$$
e<0.0132,\quad |u|<0.163,\quad
H^2\le\mu\left(\frac{1}{2\mu}-\frac{1}{a^2}\right)^2 <0.025^2 .
$$

The last expression increases with $a$ and decreases with $\mu$ in this region. The expansion equation similarly gives

$$
\dot H\le a^{-2}-2\mu/a^4-3u^2 < S-3u^2,\qquad S=0.0067,
$$

since $a^2<4\mu$. Write $I(t)=\int_0^t u^2\,ds$ from the cut. Then

$$
I(t)\le(St+0.0115)/3,\qquad
r^{1/4}\le1.084(0.054+10I(t)/4).
$$

The second inequality follows from $a_i/a<1.084$, $r_i^{1/4}<0.054$, and $d(ar^{1/4})/dt=K a u^2/4$ wherever $r>0$. Since $a^4r$ cannot decrease, a zero interval before onset contributes nothing.

## Three speed comparisons

All times are deadlines measured from the cut, subject to the exclusions above. A proposed first zero of $H$ must obey the same estimates by continuity.

1. **By 0.01 the field clears the shoulder at $\phi=0.00123$ with $u>0.0205$.** Until that time $I\le0.01(0.163)^2$, so $\gamma<0.0021$. On the initial positive climb $b^2<0.011$ and $d(V+u^2/2)/d\phi=-(3H+b^2+\gamma)u$. The maximum energy loss through the shoulder is bounded by $(0.011+0.0021)0.163(0.00123-\phi_i)$. Subtracting this from $V_i+0.99v^2/2$ in each box leaves more than $0.01272+0.0205^2/2$. Since $V\le0.01272$ there, the speed stays above 0.0205 throughout this short path. The expansion rate can gain at most $0.01S$.
2. **By 4.1 the speed is at least 0.048.** Beyond the shoulder $b^2<0.0052$ and $-V'>0.0025(3.19-\phi)$. Until first reaching 0.048 after the shoulder, $I\le0.01(0.163)^2+4.1(0.048)^2$ and $\phi\le0.00123+4.1(0.048)$. Hence $\gamma<0.0062$ and $\dot u>0.0068$, enough to meet the deadline. The total possible gain in $H$ through this stage is bounded by
   $$
   0.01S + \frac{1}{0.0068}\int_{0.0205}^{\sqrt{S/3}}(S-3v'^2)\,dv' <0.0123 .
   $$
   Only speeds where $\dot H$ could be positive contribute. Thus $H$ stays negative.
3. **By 7.5 the speed is at least 0.065 and it stays at least this large through time 12.** Until reaching 0.065 after the previous stage, $\phi\le0.00123+7.5(0.065)$ and the integrated bound on $I(7.5)$ gives $\gamma<0.015$. Thus $\dot u>0.005$, enough to reach 0.065 by 7.5. Through time 12 the global speed bound gives $\phi\le0.00123+12(0.163)$ and the bound on $I(12)$ gives $\gamma<0.029$. At $u=0.065$ these bounds imply $\dot u>0$, preventing a downward crossing. These arguments also apply if an intermediate speed target has already been exceeded on entering a stage.

Once $u\ge0.048$ in the second stage, $H$ decreases. Continuing from 7.5 to 12 would then give $H(12)<(S-3(0.065)^2)(12-7.5)<-0.025$, contradicting the junction bound. A regular continuation must encounter a no-turn exclusion by then.

Under the [compact-field assumptions](field_range.md) at 50 micrometers, $K<6.418\times10^{-14}N^2$. Thus even anomaly magnitudes through 12,480,000 lie in the excluded range for these seeds. Larger values alone do not guarantee a turn. A different potential, new incoming power, an altered kinetic term or a different preparation requires a new test.

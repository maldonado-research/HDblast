# How much work does the long wave do on fixed histories?

The [transport bound](paths.md) concerns prescribed, piecewise linear histories. For a fair comparison we reran the local particle response on **those same interpolants**, without letting the new particle current alter the waves. The long wave gains energy in the two cases with coincident maxima and loses energy in both cases with separated maxima. All signs are numerical. The transport estimate bounds a change from the continuous local reference, so interpreting it requires allowing for numerical error in this calculation.

| Geometry and pulse | Final $s$ | Creation work from harmonic 3 | Conduction work from harmonic 3 | Sum $K_3$ |
|---|---:|---:|---:|---:|
| Coincident, 0 | 705360 | 1.77619 × 10⁻¹⁰ | −6.78146 × 10⁻⁷ | −6.77969 × 10⁻⁷ |
| Coincident, 1 | 745008 | 2.78424 × 10⁻⁹ | −1.04034 × 10⁻⁵ | −1.04007 × 10⁻⁵ |
| Separated, 0 | 745008 | 6.38206 × 10⁻⁷ | 2.85376 × 10⁻³ | 2.85440 × 10⁻³ |
| Separated, 1 | 745008 | 6.21435 × 10⁻⁷ | 2.09191 × 10⁻³ | 2.09254 × 10⁻³ |

The endpoints match the transport comparison. There is no spatial motion here. Each cohort is born with zero initial kinetic momentum, keeps its birth location and accelerates under the local electric field. New production is unsuppressed by prior occupation. The work includes the energy supplied at birth.

## Reference integral

Read $y_3,y_{12},\alpha$ from [the archived trajectories](paths.npz) and interpolate each linearly in $s$. Set $d\eta=ds/\alpha$. At a point take $V_3=(r,0)$, $V_{12}=\sqrt{11}\,t^5(\cos\psi,\sin\psi)$, with $r=\sqrt{2t}$ or $\sqrt{2(1-t)}$ for coincident or separated maxima respectively. The normalized integral averages $t$ uniformly in $[0,1]$ and $\psi$ uniformly in $[0,\pi]$ by reflection. Let $Y=y_3V_3+y_{12}V_{12}$, $F=|Y|$, and let $b$ denote birth. Both charges contribute to the weight

$$
 dC_b=\frac{.303^2}{2\pi^3} F_b^2\exp(-\pi\mu^2\alpha_b^2/F_b)\,d\eta_b ,
 \qquad \mu=.28611890789888017.
$$

With $P=\int_b^\eta Y\,d\eta'$ and $\omega=\sqrt{|P|^2+\mu^2\alpha^2}$, the quantity sought is

$$
 K_3=\left\langle\int dC_b
 \left[\mu\alpha_b y_{3,b}\frac{V_3\cdot Y_b}{F_b^2}
 + \int_b^{\eta_f} y_3\frac{V_3\cdot P}{\omega}\,d\eta\right]\right\rangle .
$$

At vanishing field the whole birth integrand is zero. The implementation skips $F_b<.0045$. Monotonicity of $F^2e^{-c/F}$ and $Fe^{-c/F}$ bounds the discarded conduction and creation terms by substituting .0045 in these factors, $c=\pi\mu^2(.999)^2$, $\eta_f\le745008/.999$, $|y_3|<.03$, $|V_3|<1.415$, and $.999<\alpha\le1$. Their combined absolute contribution is below $1.3\times10^{-22}$.

## Chord integration

The [independent integrator](local.cpp) accumulates the two modal impulses $\int y_n ds/\alpha$ separately. Over each step or partial step we integrate their linear-over-linear interpolants by a midpoint expansion in the relative radius change. With midpoint values $\bar\alpha,\bar y$ and half changes $\delta\alpha,\delta y$, write $d=\delta\alpha/\bar\alpha$. In units of $\Delta s/\bar\alpha$ the integral is

$$
 \bar y+(\bar y d^2-\delta y d)(1/3+d^2/5+d^4/7+\cdots).
$$

We keep the first two terms in parentheses. The radius bounds alone give $|d|<.000501$.

Join the endpoints $U_0,U_1$ of the extended momentum $U=(P_x,P_y,\mu\alpha)$ by a straight chord on each integration segment. Allocate the long impulse linearly along that chord. Its product with the following mean velocity gives the conduction contribution. Write $D=U_1-U_0$, $Q=U_0+U_1$, $S=|U_0|+|U_1|$, $v=|D|^2/S^2$. Then

$$
 \int_0^1\frac{U_0+\xi D}{|U_0+\xi D|}\,d\xi
 =\frac{Q+c(v)[vQ-D(D\cdot Q)/S^2]}{S},\qquad
 c(v)=\frac{\operatorname{atanh}(\sqrt v)/\sqrt v-1}{v}.
$$

To verify this identity, the component along $D$ integrates by differentiating the norm. In the orthogonal subspace the numerator is constant and the reciprocal norm integrates to $2\operatorname{atanh}(|D|/S)/|D|$. For $v<.001$ use $c(v)\simeq1/3+v/5+v^2/7+v^3/9$ with absolute remainder below $10^{-13}$. This approach resolves a rapid speed change near birth on a straight chord. The approximation of a curved trajectory by chords still requires refinement.

Run `python -I -B local.py` with NumPy, SciPy and g++ to compare to [the recorded integrals](local.json). The [driver](local.py) uses two Gauss–Legendre birth times per segment. The table uses 32 Gauss–Legendre radial points and 12 Gauss–Legendre angular points. The maximum relative changes in $K_3$ across the four paths were below the following values.

| Quadrature change | Maximum |
|---|---:|
| 16 × 6 versus 32 × 12 spatial points | 3.42 × 10⁻⁵ |
| 24 × 8 versus 32 × 12 spatial points | 2.44 × 10⁻⁶ |
| Split each step in two at 16 × 6 | 1.18 × 10⁻⁵ |
| Replace Gauss angles by uniform midpoint angles at 24 × 8 | 6.05 × 10⁻⁶ |

These differences test discretization on the specified fields. They are not rigorous integration error bounds. A transported current feeding back on the waves could change the histories themselves.

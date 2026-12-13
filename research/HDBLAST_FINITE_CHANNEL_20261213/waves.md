# Quantum wave bounds when a line can return energy

**A reflected force can have either sign.** The wave estimate needs a bound on its integral in absolute value. For both reflecting ends, the energy on a single round trip controls this integral even when echoes overlap. The result below covers the same one- and two-wave preparations as the [previous study](../HDBLAST_AFTER_CREST_20261213/inclusion.md) with the cutoff ranges specified here.

## 1. Scope

Use either archived incident amplitude at either resolution, zero incoming amplitude after the last sample, the same contact geometry and constraint allowance, and the finite local Dirac dynamics of the [one-wave estimate](../HDBLAST_AFTER_CREST_20261213/waves.md). Keep $q=.303$, $0\le Z_E,Z_m\le.04$ fixed, initial squared magnetic norm at most $10^{-35}$, zero initial electric field and $0\le C_0\le I$ with initial excitation at most $10^{-28}$. The momentum cutoff $K\le2.5\times10^{10}$ is fixed. The local charged states omit transport, magnetic deflection and collisions.

* For one volume-normalized curl profile with $2\le |n|\le12$ and pointwise norm bounded by $M_*\le10$, take $K\ge3\times10^8 M_*+3$. This includes the earlier invariant Hopf family under its symmetry assumptions.
* For the [two polar profiles](../HDBLAST_AFTER_CREST_20261213/pair.md), with absolute curl indices $N_i$ independently chosen from 9 through 12, either sign independently and arbitrary seed split, take $K\ge1.6\times10^9$.

Replace the added fluid by the [line](channel.md) or its [finite approximation](cutoff.md). Its nonnegative density $r$ has pressure $r/3$. The scalar feels $-h$ and $\dot r+4Hr=hu$. Write $h=d u+h_m$ with $d\ge0$. This decomposition is for estimating the force. The terms need not store energy separately. Use $v=\alpha u$, $s=\int_0^t dt'/\alpha$ and the wave clock $\eta=\lambda s$. The shell coupling to the waves is $B$. Let $Q_+$ be their positive auxiliary energy including charged excitation and $r_+=\epsilon Q_+/\alpha^4$.

Consider any contracting prefix from contact through at most nine proper model units, with
$$
 .94\le\alpha\le1,\quad -.03\le H\le0,\quad |u|\le.2,\quad
 V\ge0,\quad E_+=V+u^2/2+r+r_+\le.02 .
$$
Require the integral bound
$$
 \int_0^t (|V_\phi|+\alpha |h_m|)\,dt'\le18.8 . \tag{1}
$$
Then throughout that prefix the following strict bounds hold for the waves and charges alone,
$$
 Q_+<3.05\times10^{11},\qquad
 |\widetilde r|<8\times10^{-14},\qquad
 |\widetilde{\mathcal T}|<10^{-10},\qquad
 |f|<4\times10^{-9},\qquad
 \left|\int_l^t f\,dt'\right|<3.4\times10^{-15}
$$
for any $0\le l\le t$, where $f=\epsilon B\,x\cdot y/\alpha^4$ is the direct wave term in the scalar equation. The same density and trace bounds hold for the positive density $r_+$ and raw trace $\mathcal T_+$. The integrated estimate concerns the force along a solution. Sensitivity of that solution to a change of equations requires a separate argument.

## 2. Checking the force budget

The no-return law $h=z u/\alpha^3$ has $h_m=0$. For the reflecting law let $A_{\rm out}(s)=v(s)-R A_{\rm out}(s-D)$, zero before contact, with $R=\pm1$. Use $d=z/\alpha^3$, so
$$
 h_m=-2zR\,\alpha^{-4} A_{\rm out}(s-D),\qquad
 E(s)=z\int_{s-D}^s A_{\rm out}(\sigma)^2\,d\sigma .
$$
For the exact line $E=\alpha^4 r\le.02$. For a finite approximation use the exact line on the **same** velocity history. Allow $E\le.020002$ and an additional force error bounded in magnitude by $10^{-6}/\alpha^4$, counted in $h_m$. The [cutoff estimates](cutoff.md) specify when the comparison is available. For example, if the force error is at most $10^{-6}$ in proper units, integrating the work difference gives an energy difference at most $9(.2)10^{-6}$.

Let $0\le z\le2$ and $D\ge1.5$. The interval contributing a return has length $L=(s-D)_+\le9/.94-1.5$ and divides into at most six intervals of length at most $D$. On each, $z$ times the integral of $A_{\rm out}^2$ is at most $.020002$ by using the line energy at its right endpoint. Cauchy–Schwarz gives
$$
 2z\int_0^s\alpha^{-2}|A_{\rm out}(\sigma-D)|\,d\sigma
 \le\frac{2\sqrt{6 L z(.020002)}}{.94^2}<3.16 .
$$
This is the proper-time integral of $\alpha$ times the absolute reflected term. With the finite force error included, $\int\alpha |h_m|dt<3.2$. Hence **$\int |V_\phi|dt\le15.5$ suffices**, allowing a return across the crest if the integral is checked. A different sufficient test for (1) is $\int\alpha|h_m|dt\le18$ with $|V_\phi|\le17$ through .03 and $|V_\phi|\le.032$ thereafter.

## 3. Work before a possible impulse limit

Let the vector of electric impulses satisfy $A'=y$, $A(0)=0$ with primes in $\eta$. Use $x=x_0+cA$ for diagonal signed frequencies $c_i=n_i/(a_0\lambda)$. Write $X=3.17\times10^{-18}$, $c_*=5.65\times10^{-9}$ so $|x_0|\le X$ and $|c_i|\le c_*|n_i|/12$. Define
$$
 W=x_0\cdot A+A\cdot cA/2,\qquad W'=x\cdot y .
$$
Stop provisionally at $Q_+=S$ or at the first indicated impulse limit. The one-mode row uses $L_1=3\times10^8$. The pair uses $L_2=1.6\times10^9$.

| System | $S$ | Impulse limit | Bound on magnetic norm | Bound $P_*$ on the range of $W$ |
|---|---:|---|---|---|
| Single | $6.5\times10^{10}$ | $\lvert A\rvert=L_1$ | $X+c_* L_1$ | $2X L_1+c_* L_1^2/2$ |
| Pair | $3.05\times10^{11}$ | $\sqrt{N_i}\lvert A_i\rvert=L_2$ | $X+.4083c_* L_2$ | $2(.472)X L_2+c_* L_2^2/12$ |

For the pair, $\sum_i 1/N_i\le2/9$ and $\sum_i N_i\le24$. Weighting the impulses by the square root of the index bounds each quadratic range by $c_* L_2^2/24$ regardless of sign. These bounds give $|f|\le\epsilon B|x|\sqrt{2S/.96}/.94^4<4\times10^{-9}$. As in the [earlier impulse calculation](../HDBLAST_AFTER_CREST_20261213/waves.md), monotonicity of $\alpha^{-3}$ bounds the absolute signed integral of $f$ by $\epsilon B P_*/(\lambda .94^3)$.

The velocity now satisfies
$$
 \dot v=\alpha(2b_s j-V_\phi-f-h_m-2Hu)-(b_s^2+d)v .
$$
The first term has absolute integral below $302(.009)+18.8+9(.012+4\times10^{-9})$. Here $b_s\le151$ and $\int|j|dt<.009$ by the input energy and duration. Since $v(0)=0$ and the coefficient of $-v$ is nonnegative, the argument using the derivative of $|v|$ in the earlier proof bounds **each** one-sided variation by this integral. Thus $\operatorname{Var}(v)<44$ and each one-sided variation of $g=Bv/\lambda$ is below 249. No sign is assumed for $h_m$.

The change of channel preserves the total energy equation and adds no gravitational trace. The earlier integrated mass-work estimate still uses $|\dot H|<1300$ and the same bounds on $\alpha,H$. Integration by parts in $\int g\,dW$ and that mass estimate give
$$
 Q_+\le 2\times10^{-28}+249P_*+2.8\times10^{-6}\sqrt S+.002 S<S .
$$
The [arithmetic checker](waves.py) also verifies the stated density and trace ceilings including finite subtraction shifts.

## 4. Why the impulses cannot reach their limits

Use conformal ceiling $T_*=4.34\times10^9$, transverse radius $U=3$, trim $\delta=.003$, $\rho=1-2\delta$, and $\mu_*=.28612$. At a proposed hit use the [matrix scattering estimate](../HDBLAST_PAIR_SOURCE_20261213/cone.md). If the local longitudinal terminal displacement is at least $l>0$ and the perpendicular displacement has squared magnitude at most $b$ throughout the history, the vacuum gain per unit normalized volume is at least
$$
 G(l,b)=\frac{.999 q^2\rho^2 l^3}{2\pi^3\mathrm e T_*}
 \exp\left(-\frac{\pi T_*(\mu_*^2+b)}{\rho l}\right).
$$
The transverse disk factor exceeds $.999$ using the maximum longitudinal magnitude in each case. The gain is an intermediate squared amplitude norm before correcting for endpoint projectors and the initial covariance.

For one mode the [weighted inverse-profile argument](../HDBLAST_AFTER_CREST_20261213/waves.md) gives integrated gain at least $G(L_1,0)>7\times10^{10}$. The squared endpoint error is below 64. The initial covariance costs less than $4\times10^{-9}$ in amplitude norm. Thus the square root of the charged excitation exceeds $\sqrt{G(L_1,0)}-9>\sqrt S$.

For the pair the two profile magnitudes are $\sqrt{N_i-1}|z_i|^{N_i-2}$ in sphere coordinates $(z_1,z_2)$. The weighted impulse limits imply that the total local displacement never exceeds $.958 L_2$, since $\sqrt{(N_i-1)/N_i}<.958$ and $\sum |z_i|^{N_i-2}\le1$. The selected cylinders fit in the canonical ball. At a hit of index $i$ use the longitudinal axis of its profile with the terminal sign. The variable $w=1-|z_i|^2$ is uniform on $[0,1]$. Take 48 adjacent strips of width $1/20000$ beginning at zero. For a strip with right endpoint $w_j=j/20000$, set
$$
 b_j=(.958L_2)^2 w_j^7<4,\qquad
 l_j=.9428(1-w_j)^5 L_2-2 .
$$
The other profile contributes at most $\sqrt{b_j}$ in any direction throughout the prefix. The tested profile at the hit contributes at least $\sqrt{8/9}(1-w_j)^5 L_2$ along the chosen axis. Thus the integrated gain exceeds $3.1\times10^{11}$ by summing $G(l_j,b_j)/20000$. The squared endpoint error is bounded by
$$
 \frac{48}{20000}\frac{q^2 U^2[\mu_*^2+(U+2)^2]}{4\pi^2\delta}<1 .
$$
The same covariance allowance leaves a charged excitation greater than $S$. Both systems contradict the fact that the excitation is at most $Q_+$. No proposed first limit can be reached.

For the finite approximation, all estimates may be applied on a common prefix up to the first proposed violation of the force or wave bounds. The cutoff comparison must provide strict error margins there. The result concerns the stipulated finite local charged dynamics. It provides neither a collision model nor a thermal particle yield.

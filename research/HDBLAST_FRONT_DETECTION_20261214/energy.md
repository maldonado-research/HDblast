# An upper bound on a signal just inside the geometric front

The geometric edge tells us where to look. How much signal can a detector receive there? The following estimate bounds the **entire retarded solution** in a thin strip behind the edge. It uses finite propagation and a wave energy inequality. The calculation needs no lower bound on the angle of incidence, no geometric-optics remainder and no assumption that a single ray dominates the field.

## Statement

Use the [matched geometry](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md), [optical coefficient bounds](../HDBLAST_COMPACT_PULSE_20261214/cones.md) and [linear tensor reduction](../HDBLAST_COMPACT_PULSE_20261214/source.md) with quiet initial data and no extra incoming wave. We require a regular background on the null triangle, the exact mass constraint and the post-input energy laws there. Assume smooth coefficients up to the shell, or regular joins where the energy and domain-of-dependence estimates hold by continuation. The result is conditional on these inputs.

Reset conformal time at a launch. Let $0<L\le .12$ be the elapsed conformal time and $\Theta(0,L)$ the maximum angular reach between the two shell clocks. Write $\rho=.4/47$ for the comoving angular radius, $\chi$ for the angle from this launch's center along the observation arc, and $\delta$ for a strip width. Consider

$$
 0<\delta\le .001,\qquad
 \rho+\Theta(0,L)-\delta\le\chi\le\rho+\Theta(0,L).
$$

The wave is zero farther out on the same arc before wraparound. The bounds below apply to every point of this strip, including its endpoints.

Use the [normalized cap](../HDBLAST_COMPACT_PULSE_20261214/source.md#1-angular-profile-and-physical-stress) with exponent $p$ and odd angular profile
$$
 w(s)=N_{\rho,p}\,s(1-s^2/\rho^2)_+^p .
$$
For the two matched examples $(p,m)=(12,6)$ and $(6,2)$, the scalar channels use temporal powers $n=m,m+1$ and a common cutoff equal to one through proper time $.012$. Keep the **physical powers of the radius** $b=6,7$ respectively. In particular, replacing the temporal powers by 2 and 3 leaves these factors unchanged. The same estimate applies separately to the two channels with distinct powers or normalizations. Allow integer $0\le n\le7$, with integer $p\ge3$ on the cross channel $(b=6)$ and $p\ge4$ on the plus channel $(b=7)$. The temporal function is $\tau_+^n/n!$ times the cutoff. Exponent zero means a step at launch. Any extra normalization of a drive multiplies its own bound by the absolute normalization factor. For the limiting spatial regularity, the highest angular derivative used on each channel can jump, but is locally bounded. The spectral multipliers of the [tensor seed](../HDBLAST_COMPACT_PULSE_20261214/source.md#why-this-scalar-profile-represents-a-compact-tensor-drive) gain $p+2$ angular Sobolev orders. A point in three dimensions lies in $H^{-2}$, so after $b-3$ derivatives the applied stress remains at least square integrable in angle.

Let $d_j^{(b)}$ denote $\partial_\chi^j\psi_b$ on the shell, where $\psi_b=r^{3/2}\sin\chi\,F_b$ is the rescaled scalar in the earlier reduction. For $0\le j\le b-3$ put
$$
 \begin{aligned}
 S_{bn}(\delta)&=3(4.56)^{5/2-b}\,(4.65\delta)^n/n!,\\
 A_j(\delta)&=N_{\rho,p}\,\rho(2/\rho)^p
 \frac{p!}{(p-j)!}\delta^{p-j}
 \left(1+\frac{1+p/2}{p-j+1}\frac{\delta}{\rho}\right)^j,\\
 D_j^{(b)}&=(5+55000\delta)\,
 S_{bn}(\delta)\,\frac{\delta A_j(\delta)}{\sqrt{2(p-j)+1}} .
 \end{aligned}
$$

Then $|d_j^{(b)}|\le D_j^{(b)}$. For a convenient uniform bound put $q=\rho+L-\delta$, $u=1/q$, and $P=|Q_s|/[2(4.56)^{3/2}(q-q^3/6)]$ with $Q_s$ the prescribed stress amplitude. The [angular readout](../HDBLAST_COMPACT_PULSE_20261214/source.md#2-scalar-evolution-and-tensor-readout) yields

$$
 \begin{aligned}
 |H_\times|&\le P\left[
 D_3^{(6)}+2uD_2^{(6)}+(3u^2+4)D_1^{(6)}+(3u^3+5u)D_0^{(6)}\right],\\
 |H_+|&\le P\left[
 D_4^{(7)}+2uD_3^{(7)}+(3u^2+4)D_2^{(7)}
 +(3u^3+5u)D_1^{(7)}+3(1+u^2)^2 D_0^{(7)}\right].
 \end{aligned}
$$

Indeed $0<q\le\chi<.13$, so $\cot\chi\le u$ and $\sin\chi\ge q-q^3/6$. Absolute coefficient sums allow for cancellation loss. For matched powers both bounds scale as $O(\delta^{p+m-2})$ at fixed radius, hence as the **sixteenth power** for the original profile and the **sixth power** for the less smooth profile. These are upper bounds. The [earlier leading power](../HDBLAST_COMPACT_PULSE_20261214/source.md#4-the-first-signal-from-the-edge-of-a-fixed-cap) of 16.5 for the original pulse is a separate, more local, conditional asymptotic statement in a retarded time variable. An inequality with a weaker power is useful because it holds at a specified finite width.

If a rational upper bound on the normalization is needed, the defining integral and $\sin s\ge s(1-\rho^2/6)$ give
$$
 N_{\rho,p}\le
 \left[4\pi\rho^3(1-\rho^2/6)\,
 \frac{2^p p!}{(2p+3)!!}\right]^{-1}.
$$
The fraction is $\int_0^1 v^2(1-v^2)^p\,dv$ by the beta integral.

## 1. Restrict the drive to what can reach the strip

Write $t=(x+z)/2$, $y=(z-x)/2$, where the ingoing and outgoing null labels obey $0\le x\le z\le L$. The shell is $y=0$. For angular derivative $j$ the field $v=\partial_\chi^j\psi_b$ satisfies
$$
 v_{tt}-v_{yy}-Jv_{\chi\chi}+Vv=0,\qquad
 -v_y(t,0,\chi)=c(t)v(t,0,\chi)+g(t)w^{(j)}(\chi).
$$
Here $g=3a^{5/2-b}W(\tau)\tau^n/n!$, $d\tau=a\,dt$ on the shell, $W$ is the temporal cutoff, $c=3a(1+\varepsilon)/2$ and $\varepsilon$ is matter density in tension units. The coefficients are independent of angle. Work on the signed angular line with the original odd extension. Distant copies cannot reach this short experiment.

A disturbance emitted at angular coordinate $s$ at shell time $e$ can reach the receiving point only if $s\ge\chi-\Theta(e,L)$. Traveling along the shell for time $e$ and then using an optimal bulk path gives $\Theta(0,L)\ge e+\Theta(e,L)$. Thus the only part of the applied drive that can contribute satisfies
$$
 s\ge\rho-\delta+e,\qquad s\le\rho,\qquad 0\le e\le\delta .
$$

This uses finite propagation for the principal metric $-dt^2+dy^2+J^{-1}d\chi^2$ with a local Robin boundary. To see why the lower-order boundary term leaves the causal domain unchanged, take the difference of solutions with matching boundary drives in the backward cone. Multiplication by $\exp(c(t)y)$ reduces its boundary condition there to homogeneous Neumann. Even reflection across $y=0$ gives a wave with Lipschitz principal coefficients, bounded lower terms on smooth compact patches and no delta source at the boundary. The usual local energy inequality on the backward cone gives uniqueness there. Reflected causal paths fold into allowed paths in the original triangle. The incoming characteristic $x=0$ has zero data. These observations also justify replacing the distant angular copies by zero.

Choose $\delta<d<.002$. For the calculation of this derivative alone, replace $w^{(j)}$ by
$$
 F(s)=\mathbf 1_{[\rho-d,\rho]}(s)w^{(j)}(s),\qquad
 \widetilde F(s)=F(s)-F(s+d),
$$
using $\widetilde F$ as the new drive. Set $g$ to zero after time $d$. The extra negative copy lies entirely outside the backward cone of the strip. So does every change in the applied drive. Crucially the derivative is taken **before** localization. No derivative of a sharp cutoff is required. The modified scalar problems are auxiliary estimates, with no requirement that their sources reconstruct a common physical stress elsewhere. Step cutoffs can be smoothed in the unused gap and obtained by limits in the energy estimates below. The added copy cancels the zero angular frequency and permits a stronger pointwise estimate.

## 2. Coefficients used in the energy estimate

The [background assumptions](../HDBLAST_COMPACT_PULSE_20261214/cones.md#1-the-angular-speed-inside-the-null-triangle) are $4.56<a<4.65$, $1<B<1.03$, $9.4<M<9.5$ and $0<A=3a(\varepsilon+p_{\rm shell})\le.034$. The exact shell constraint gives $2BH=1+a^{-2}-M/a^4-B^2$ and $1+\varepsilon=B+H$, where $H$ is the proper Hubble rate. Thus $|H|<.03$, $1+\varepsilon<1.06$ and $0<c<7.5$. From the [post-input energy law](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md#1-shell-data-and-exact-constraint), the emitted power $P_r$ obeys $\dot M=2a^4BP_r\ge0$ and $\dot\varepsilon=-HA/a-P_r$, where dots are proper-time derivatives. Consequently
$$
 \int_0^L |c'(t)|dt\le
 1.5(4.65)\left[1.07(.03)(4.65)L+
 \frac{.1}{2(4.56)^4}\right]<.13.
$$
Until $d$, the proper clock is below $.0093$, where $W=1$. For $n\ge1$, the derivative of $\log g$ with respect to proper time there is $n/\tau+(5/2-b)H>0$ for $\tau>0$. Thus the truncated $g$ first rises and then vanishes, and
$$
 |g(t)|+\operatorname{Var}_{[0,t]}g\le 2S_{bn}(d).
$$
For $n=0$, take the right-hand value at launch. Before the cutoff the variation is at most $4.5(.03)(.0093)S_{b0}(d)<.002 S_{b0}(d)$. The downward jump at $d$ replaces the $|g(t)|$ term by a variation contribution of at most $S_{b0}(d)$, so the same bound holds. The initial time contributes no work term in integration by parts since the trace is initially zero.

Use $Y$ for the optical depth, distinct from $y$. The earlier [depth estimate](../HDBLAST_COMPACT_PULSE_20261214/cones.md) gives $0\le Y<.061$, $1/r=1/a+BY$, $J=2Y_z$ and $J<1.001$. With $D=G_Y/2$ we have $D(x,0)=A(x)$ and $-3.54<D_Y=1-6M/r^2<0$. Thus $|D|<.216$ and
$$
 \log J=\int_x^z D(v,Y(v,z))dv,\quad
 (\log J)_x=-D(x,Y(x,z)),\quad
 (\log J)_z=A(z)+\tfrac12\int_x^z D_Y(v,Y(v,z))J(v,z)dv .
$$
It follows that $J>.96$, $|\partial_t\log J|<.6$, and $0<V=J(15r^2/4-1/4+9M/(4r^2))<84$. For the energy calculation extend $J,V$ to $0\le y\le t\le L$ by freezing them at $z=L$ for $z>L$ while retaining $x$. These bounds still hold almost everywhere. The extension cannot affect the requested readout since future causal paths have nondecreasing $z$.

## 3. Uniform angular-frequency estimate

Use the Fourier transform $\widehat F(k)=\int e^{-iks}F(s)\,ds$ and write $v$ in this section for the transformed field. Set
$$
 Q=16^2+k^2J,\qquad \omega=\sqrt{16^2+.96k^2},\qquad
 \lambda=1-7.5/\omega .
$$
The constant mass in this energy avoids differentiating $V$. With $v_0=v(t,0)$ define
$$
 E_0=\tfrac12\int_0^t(|v_t|^2+|v_y|^2+Q|v|^2)dy,
 \qquad E=E_0-\tfrac12 c|v_0|^2.
$$
Since $v(t,t)=0$, integration of $\partial_y|v|^2$ yields $|v_0|^2\le2E_0/\omega$ and $E\ge\lambda E_0$. Differentiate. The moving endpoint contributes zero because $v_t+v_y=0$ there. The shell Robin work cancels the derivative of the boundary quadratic except for the term containing $c'$. Bound the mass mismatch by $\int|(256-V)\overline v_t v|\,dy\le(256/\omega)E_0$. This gives
$$
 E'\le\frac{.6+(256+|c'|)/\omega}{\lambda} E
       +\operatorname{Re}\left(\overline{\partial_t v_0}\,g\,\widehat{\widetilde F}\right).
$$
For $Z=\sup_{0\le t\le L}|v_0(t)|$, the time integral of the signed source work up to any clock is at most $2 S_{bn}(d)|\widehat{\widetilde F}|Z$ by integration by parts and the variation bound above. Apply Grönwall to the integrated inequality and use $|v_0|^2\le 2E/(\omega\lambda)$. For $k\ne0$,
$$
 Z\le
 \frac{4\exp\left(\big[(.6+256/\omega)L+.13/\omega\big]/\lambda\right)}
 {\lambda\sqrt{.96}}\,
 S_{bn}(d)\frac{|\widehat{\widetilde F}(k)|}{|k|}.
$$

The prefactor is below 335 for all frequencies and below 5 for $|k|\ge512$. Indeed the expression decreases with $\omega$. For the first bound use $\omega\ge16$, exponent below $3.77$ and $e^{3.77}<43.4$. For the second use $\omega>501$, exponent below $.14$ and $e^{.14}<1.16$. Both exponential bounds follow by summing through order 17 and bounding the tail by $x^{18}/[18!(1-x/19)]$.

## 4. Invert and control the cap

The transform of the added copy gives $\widehat{\widetilde F}=(1-e^{ikd})\widehat F$. Using the transform of an interval of length $d$, Plancherel and Cauchy–Schwarz give
$$
 \int_{\mathbb R}\frac{|\widehat{\widetilde F}|}{|k|}\frac{dk}{2\pi}
 \le\sqrt d\,\|F\|_2.
$$
For $|k|<512$ the same integral restricted to this range is at most $(512/\pi)d\sqrt d\,\|F\|_2$, since $|1-e^{ikd}|\le |k|d$ and $\|F\|_1\le\sqrt d\,\|F\|_2$. Absolute Fourier inversion therefore bounds the pointwise shell trace by
$$
 (5+55000d)S_{bn}(d)\sqrt d\,\|F\|_2,
$$
where $335(512/\pi)<55000$. This estimate also controls the limit from smooth angular approximations in $L^2$ with the same copy construction. A terminal jump can be approximated by short downward tapers with the same limiting variation bound. At a step launch one may use the energy identity from $t=0^+$ with zero limiting energy. Indeed at fixed frequency the retarded solution for a bounded step has bounded first derivatives near the initial corner, and the integration interval in $y$ shrinks to zero. For fixed angular frequency the integrated wave equation depends continuously on these drives, for instance via the one-dimensional retarded integral with bounded potential and Robin term.

For $v=\rho-s\in[0,d]$ the angular profile equals
$$
 N_{\rho,p}(2/\rho)^p v^p h(v),\qquad
 h(v)=(\rho-v)(1-v/(2\rho))^p .
$$
By the product rule $|h^{(k)}|\le\rho^{1-k}(1+p/2)^k$ for $0\le k\le j$. In differentiating $v^p h$, placing $k$ of the $j$ derivatives on $h$ instead of $v^p$ reduces the falling factorial by a factor at most $(p-j+1)^{-k}$. The binomial theorem yields $|w^{(j)}(s)|\le A_j(d)(v/d)^{p-j}$. Hence $\sqrt d\,\|F\|_2\le d A_j(d)/\sqrt{2(p-j)+1}$. Letting $d\downarrow\delta$ proves the stated bound.

A normalized nonnegative receiver average supported wholly inside the strip and the quiet region obeys the corresponding maximum bound by the triangle inequality. A signed linear response adds its absolute weight integral. A sensor that also samples deeper inside the pulse needs a wider strip or a separate estimate. The theorem imposes no limit on what a calibrated inference from the entire later waveform could recover.

## 5. Bounds after calibration

To compare the two pulses, set the [integrated squared stress](design.md#equal-integrated-squared-stress) $\mathcal B=1$ for each launch. For this step require $a\le4.65$ throughout the **entire** drive of proper duration $.024$, even if a reading were made sooner. In units $\ell_{\rm AdS}=1$, write $f_n=W(\tau)\tau^n/n!$, $I_j=L_{p,j}/N_{\rho,p}^2$ and $C_k=I_k-6I_{k-1}+9I_{k-2}-4I_{k-3}$. Both $C_k$ are positive. Consequently

$$
 |Q_s|N_{\rho,p}\le
 \left[\frac{2\pi}{5}\sum_{k=3,4}C_k\,(4.65)^{-3-2k}
 \int_0^{.024}f_{m+k-3}^2\,d\tau\right]^{-1/2}.
$$

[envelope.py](envelope.py) substitutes this bound, with $\pi>3.14159$, into the component estimates. It uses rational polynomial integrals, integer square roots rounded in the required direction and a final upward rounding for $H=(|H_+|^2+|H_\times|^2)^{1/2}$. The upper bound increases with $\delta$ and decreases with $L$ in the stated range since $q-q^3/6$ increases with $q$. For $L=.006,.036,.066,.096$ the shortest duration therefore gives the weakest bound.

| Source $(p,m)$ | Upper bound on $H$ in the first nanoradian | Guaranteed depth below $10^{-7}$ for a point receiver |
|---|---:|---:|
| $(12,6)$ | $6.2844\times10^{-102}$ | 665.061005 microradians |
| $(6,2)$ | $9.3870\times10^{-37}$ | 62.682923 microradians |

[envelope.csv](envelope.csv) reports 72 ceilings. [invisible.csv](invisible.csv) uses bisection in steps of one picoradian to find the largest depth **certified by this inequality** at each level, capped at .001 radian (flagged by `limited=1`). Multiply amplitudes by $\sqrt{\mathcal B}$ for another squared budget with the same profile and geometry in linear response.

Below threshold means a detector can miss a nonzero field. With a box of half-width $h$, subtract $h$ from the listed depth for the guarantee on the box center, provided this difference is positive. These estimates alone cannot determine the sign of the difference of the two lags. A large common lag could cancel.

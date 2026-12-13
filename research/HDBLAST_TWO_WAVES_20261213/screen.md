# A bound through repeated crests

For two equal cells with full coupling ($\zeta=1$), **neither local field can reach $0.04601E_0$ in magnitude** during the interval specified below. The estimate allows any split of the magnetic seed between 3 and 12, including either pure mode. It permits arbitrarily many intervening maxima and minima. It applies to the continuous model with the stored piecewise linear incident signals.

Start each cell's sign condition when its own comoving field magnitude first reaches $.001$. Stop the estimate at the earliest subsequent zero of either activated cell or $t=.002$, whichever comes first. A tiny initial dip, or an early change in which mode dominates, is allowed. With $Y_\pm=y_3\pm y_{12}$ and wave plus particle density $r$,

$$
 |Y_\pm|<.046,\qquad |Y_\pm|/\alpha^2<.04601,\qquad
 r<2.1\times10^{-24}.
$$

At the primary split $f=.001$ there is no zero after activation through $s=400000$. A further, conditional result applies at [the Cloud 9 undamped comparison deadline](https://doi.org/10.5281/zenodo.25138060). If the sign condition lasts to $s=600000$, even a subsequent loss of screening leaves $r<4\times10^{-11}$ through $s=735996$ under the energy assumptions below. The timing is a hypothesis for this last conclusion. The bound does not certify a computed reversal time.

## Equations and assumptions

Use the [Cloud 8 contact inputs and shell equations](https://doi.org/10.5281/zenodo.25137494) for either pulse at either stored resolution. Use their constants, project the gap mass at fixed $H$ and put $|x(0)|^2=10^{-35}$ into the two magnetic modes with $y(0)=0$, no particles and no reserve. The symbols $x,y$ denote two-component vectors with Euclidean norms $|x|,|y|$. Dots denote receiver time $t$ derivatives. Write $s=\lambda t$ and use a prime for the conformal particle clock $d\eta=ds/\alpha$ with $\alpha=a/a(0)$. Then

$$
 c_n=\frac{n}{a(0)\lambda},\qquad g=\frac{B\alpha u}{\lambda},\qquad x_n'=c_n y_n,
 \qquad F_\pm=(g-c_3)x_3\pm(g-c_{12})x_{12}.
$$

The equal-volume average and half-difference of the two local currents enter the two mode equations. Taking their sum and difference back to the cells gives $Y_\pm'=F_\pm-J_\pm-J_{b,\pm}$, with **no current from the opposite cell** in this equation. Both modes remain in the drive $F_\pm$. The cancellation depends on the projection.

In either cell write $A'=Y$, $b=A-A_{\rm birth}$ and $\omega^2=b^2+\ell^2+\mu^2\alpha^2$. With $\ell^2=|Y_{\rm birth}|z/\pi$, a new cohort at its birth time has weight

$$
 dC=\kappa Y^2 e^{-\pi\mu^2\alpha^2/|Y|}d\eta\,e^{-z}dz,\qquad
 \kappa=\frac{q^2}{2\pi^3},\quad q=.303 .
$$

This counts both charges. The transverse law can also be any nonnegative probability measure of mean one on $z\ge0$. Use a fresh source with zero weight at $Y=0$. Below $|Y|=.001$ one may multiply the source by a factor in $[0,1]$, applied consistently to the energy and currents. For measurable source suppression below threshold, differential inequalities hold almost everywhere. The total weight ever born in a cell below that threshold in this interval is less than $10^{-100}$. The estimate on weight alone gives no bound on a quantum phase.

Take $J=\int b/\omega\,dC$, $D=\int\omega\,dC$, $M=\int\mu^2\alpha/\omega\,dC$ and $YJ_b$ equal to the birth energy per unit $\eta$. Thus $J_b$ has the sign of $Y$ or vanishes. Overbars denote the equal-cell average. The work identity reads

$$
 Q=\tfrac12(|x|^2+|y|^2)+\bar D,\qquad Q'=g\,x\cdot y+\alpha'\bar M,\qquad
 r=\epsilon Q/\alpha^4,\quad \epsilon=2\times10^{-25}.
$$

There is no supplied power besides the incident flux. This argument treats one local population per cell, with no transport, scattering, magnetic deflection or other species.

## Shell and drive bounds

Work until a hypothetical first hit of $R=.046$ by either $|Y|$, subject to the stopping rule above. First impose $-.03<H<0$, $|u|<.168$ and $|\phi|<.0004$ by continuity. These bounds improve themselves. Indeed $\alpha\ge1-.03t>.9999$ and $4.69<a<4.71$. The scalar potential is nonnegative in this range. The total energy $e=V+u^2/2+r$ obeys

$$
 \dot e=j^2-P-3H(e+\bar p),\qquad
 P=(j-b_su)^2,\qquad |{\bar p}|\le e.
$$

The checker encloses $\int_0^{.002}j^2dt<.01313$. Taking the maximum of $e+\int_0^tP\,dt$ on the elapsed interval bounds it by $(10^{-60}+.01313)/(1-.18\times.002)<.0132$. Hence $|u|\le\sqrt{2e}<.168$ and $|\phi|<.168\times.002$. The junction identity eliminates the gap mass,

$$
 \dot H=-a^{-2}-2H^2+2e(2+e)-(1+e)(3u^2+4r-\mathcal T)-j^2-P,
 \qquad 0\le\mathcal T=\epsilon\alpha\bar M/\alpha^4\le r .
$$

The upper bound $\dot H<.009$ keeps $H$ negative given $H(0)<-.000045$. For the lower bound use $3u^2+4r-\mathcal T\le6e$, $H(0)>-.000046$ and $\int(j^2+P)dt<.0264$. These give $H>-.03$, closing the argument independently of the field bound.

Set $c=5.65\times10^{-9}$, $g_*=1.94$ and $X=|x_3|+|x_{12}|$. Then $c_n<c$, $|g|+c<g_*$ and $\eta<906000$. Because $|y_3|+|y_{12}|=\max|Y_\pm|\le R$,

$$
 X\le X_0+c R\eta,\quad X_0=5\times10^{-18},\qquad
 Q\le 5\times10^{-36}+g_* R(X_0\eta+cR\eta^2/2)<10 .
$$

Here $\alpha'\le0$ makes mass work nonpositive. This proves the stated density bound up to any first hit and gives $|G|=|\epsilon B x\cdot y|/\alpha^4<1.3\times10^{-20}$ in the scalar equation.

Two estimates control $F_\pm'$. First, define

$$
 N=\sqrt{2Q}+\sqrt{g_*/c}\,|x| .
$$

The work identity and $|x'|\le c\sqrt{2Q}$ give $N'\le\sqrt{g_* c}\,N$ using upper one-sided derivatives or a positive regularization under the square roots. Up to $t_d=.00048$ the exponent $\sqrt{g_* c}\,\eta$ is below 23. Therefore $X\le\sqrt2|x|\le X_0(1+\sqrt{c/g_*})e^{23}<5\times10^{-8}$ there. Subsequently use

$$
 X\le 5\times10^{-8}+cR\lambda(t-t_d)_+/.9999 .
$$

Second, [screen.py](screen.py) encloses the scalar acceleration on the incident knots. It gives $|\dot u|<5600$ and $(t-t_d)_+|\dot u|<.05$ under the preceding bounds. It uses the exact binary64 knot values, rounding the endpoints outwards on a $10^{-18}$ grid. On each segment start with the speed bound above and its implied range of $\phi$. Enclose $2b_s j-b_s^2u-V_\phi$ by interval arithmetic, adding $[-.02,.02]$ for $-3Hu-G$. The coupling decreases with $|\phi|$ and $V_\phi$ increases in the stated box. Integer tenth powers verify each bracket for $b_s$. Integrating the acceleration and speed ranges over all partial durations tightens the boxes four times before propagation to the next endpoint. Each pass encloses the trajectory conditional on reaching that time. This also covers a terminal partial segment.

Differentiating the two drives now gives

$$
 |F_\pm'|\le \frac{B}{\lambda^2}(|\dot u|+|Hu|)X+g_*c R
 <6.61\times10^{-10}.
$$

## Why a first hit is impossible

Orient the candidate cell by the sign at its putative hit. Write $w$ for the oriented $Y$, $v$ for the oriented $F-J$ and $h$ for the oriented $J_b$, so $w'=v-h$. The sign rule gives $w\ge-\delta$ with $\delta=.001$. Jensen's inequality for the birth energy gives

$$
 |h|\le\kappa R e^{-.256/R}\sqrt{\mu^2+R/\pi}<h_*=9\times10^{-8}.
$$

For the unoriented conduction current, differentiating each existing cohort gives

$$
 J'=Y\int\frac{\ell^2+\mu^2\alpha^2}{\omega^3}\,dC
     -\mu^2\alpha\alpha'\int\frac{b}{\omega^3}\,dC .
$$

Newborns contribute no boundary term because $b=0$. The second term is bounded by $|\alpha'|\int dC/(2\alpha)$ and the total cohort weight is below $.012$ by the rate bound at $R$. The first term always opposes growth of $v$ when $w\ge0$. At earlier $w<0$ the entire past weight is below $10^{-100}$ and its kernel is at most $1/(\mu\alpha)$. These bounds and the drive estimate give

$$
 v'\le A_*=6.8\times10^{-10}.
$$

Whenever $v>h_*$, $w'\ge v-h_*>0$. Starting at the last $v=h_*$, which exists since $|v(0)|\le cX_0$, integrate $(v-h_*)v'\le A_* w'$. Globally this yields

$$
 v\le h_*+\sqrt{2A_*(w+\delta)},\qquad w'<8.3\times10^{-6}.
$$

For $w\ge w_0=.035$, consider the last crossing of $w-\rho$, with $\rho=.0003$. The rise takes at least $\rho/(8.3\times10^{-6})$ in $\eta$, so the field supplies more than one unit of positive impulse after that crossing. Thus the latest unit of impulse came entirely from fields at least $w-\rho$, irrespective of earlier extrema.

In that unit let $p\in[0,1]$ be impulse since birth. Per unit impulse the source supplies at least $.00147(w-\rho)e^{-.258/(w-\rho)}$ in weight. For the kernel use $m_-^2=(.28611\times.9999)^2$ in the numerator. Convexity of $(p^2+x)^{-3/2}$ and the mean of $z$ bound the averaged reciprocal denominator below by $(p^2+U^2)^{-3/2}$ with $U^2=.28612^2+R/3.14$. Integrating gives

$$
 \frac{m_-^2}{U^2\sqrt{1+U^2}}>.78,\qquad
 v'\le A_*-\mathcal L(w),\qquad
 \mathcal L(w)=.78\times.00147\,w(w-\rho)e^{-.258/(w-\rho)} .
$$

On the final interval after the last $w=w_0$, $\mathcal L(w)\ge\mathcal L(w_0)>A_*$. Hence $v$ decreases and must stay nonnegative, since $h\ge0$ and a negative $v$ would preclude reaching $R$. Using $v\ge w'$ gives

$$
 (v^2/2)'\le(A_*-\mathcal L(w))v\le(A_*-\mathcal L(w))w'.
$$

The last expression has an antiderivative even if $w$ changes direction. Evaluating at the proposed hit gives

$$
 \frac{v^2}{2}\le
 A_*(R+\delta)+h_*(\sqrt{2A_*(w_0+\delta)}+h_*)-
 \int_{w_0}^R\mathcal L(w)\,dw
 <3.27\times10^{-11}-3.89\times10^{-11}<0.
$$

The checker uses 100 equal left rectangles and the binomial bounds $(1-x/n)^n\le e^{-x}\le(1+x/n)^{-n}$ with $n=2^{20}$ and directed integer rounding. The contradiction excludes the first hit. In particular the result bounds the physical field since $R/.9999^2<.04601$.

## An interval without a reversal after activation

For the primary split set $|x_3(0)|^2=.999\times10^{-35}$, $|x_{12}(0)|^2=.001\times10^{-35}$. Work up to the earliest of the first activated zero, the first hit of $r_0=.005$ by a local $|Y|$, or $s=400000$. Before this endpoint, each local current including birth costs has magnitude below

$$
 .00149(906000\,r_0^2+r_0)e^{-51}<10^{-22}.
$$

Here the first term bounds the entire existing population and the second uses a mean birth energy below one. The same current bound holds in each mode. On each incident segment let $c_+$ and $g_+$ bound $c_n$ and $|g-c_n|$ separately from above with the speed enclosure already described. For conformal length at most $d$ use

$$
 \binom{|x_n|}{|y_n|}_{\rm out}
 \le
 \frac{1}{1-c_+g_+ d^2/2}
 \begin{pmatrix}1&c_+d\\g_+d&1\end{pmatrix}
 \left[\binom{|x_n|}{|y_n|}_{\rm in}+\binom{0}{10^{-22}d}\right].
$$

The matrix bounds the exponential of the nonnegative comparison system with off-diagonal entries $c_+,g_+$. Its geometric series majorizes both the even and odd Taylor series term by term. Placing all forcing at the start increases this upper bound because the propagator is entrywise nondecreasing. The checker verifies positive denominators and rounds the two amplitude bounds upwards at spacing $10^{-60}$. It uses the entire segment to cover partial durations.

Across all four input tables $|y_3|+|y_{12}|$ stays below $.0001$ through $s=360000$, below $.001$ through $385000$ and below $.005$ through $400000$, subject to the stopping rule. Thus the $.005$ exit is impossible. Also $|y_3|<10^{-6}$ throughout and $u>.1$ from $360000$ onward, implying $g-c_{12}>0$ there.

At activation of either cell orient $y_{12}$ so its oriented value is positive, at least $.001-10^{-6}$. Orient $x_{12}$ with the same sign. Since the last crossing of $.0001$ in this orientation, the oriented magnetic amplitude has been increasing. It must be positive by activation, since otherwise the oriented electric growth would be at most $906000\times10^{-22}$ over the whole rise. While the oriented $y_{12}$ stays above $.0001$, the oriented magnetic amplitude continues increasing and the electric decrease is at most $906000\times10^{-22}$. Returning to $.0001$ is therefore impossible in this interval, and the long mode is too small to cancel the short one. This excludes a zero after activation through $s=400000$. It permits a sign change before activation.

## What carries through a later reversal

Assume the sign rule holds through $s=s_0$ and the two modes continue with the same scalar pump, incident signal and shell energy equations. Allow any subsequent current, including zero, provided its work is accounted for, $Q\ge (|x|^2+|y|^2)/2$, $Q'\le g\,x\cdot y$ and the same pressure and trace bounds hold. Keep $x_n'=c_ny_n$. These conditions exclude fresh external power or an unaccounted mode. The shell bounds still hold without any field cap. At $s_0$ the first-passage bound gives $N<9$, hence for $s_0\le s\le735996$,

$$
 r(s)\le\frac{81\epsilon}{2(.9999)^4}
 \exp\!\left(\frac{2\sqrt{g_*c}}{.9999}(s-s_0)\right).
$$

At $s_0=600000$ the upper bound is below $4\times10^{-11}$. At $s_0=640000$ it is below $1.1\times10^{-14}$. This excludes the large energy demand of the undamped-from-contact calculation under those conditions. It gives no post-reversal electric waveform, lower bound on scalar speed or proof of the survival time. It also gives no guarantee for unequal response strengths or a general spatial field.

Run the standard-library arithmetic checks from the study directory. The first command prepares the archived Cloud 9 comparison and nested Cloud 8 inputs.

    python -I -B prepare.py
    python -I -B screen.py

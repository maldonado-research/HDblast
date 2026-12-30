# Can another encounter with the receiver supply the missing energy?

[Study](README.md) · [Calculation](recapture.py) · [Boundary data](recapture.csv) · [Earlier charge test](../HDBLAST_BACKSCATTER_20261230/charge.md)

**A particle can hit the expanding receiver again and still lose energy on every trip.** Under the bounds below, a round trip from the receiver to itself lasting $d$ units of receiver proper time has

$$
 \frac{E_{\rm hit}}{E_{\rm leave}}\le \exp(-0.20d).
$$

This applies before any visit to the emitter. Directions can vary and beams can cross. With charge carried by the same packets throughout reflection, the earlier variable-absorption bound then holds even with repeated receiver encounters. The missing fraction of energy is still **4.88% to 14.53%** on the nine full quadratures, rounding the endpoints outward.

## A sufficient set of boundary measurements

Use the [two-shell equations](../HDBLAST_BACKSCATTER_20261230/evolution.md) in AdS units, per unit solid angle. Assume a regular spherical gap with $h=1+r^2-m/r^2>0$, lapse $a>0$, and collisionless massless particles of nonnegative weight. We work where the equations below hold along each trajectory, with integrable stresses and a regular metric. The receiver starts at $R=2$, has total surface density $\sigma\ge9/8$ and expands with $k=d\log R/d\tau$. Impose

$$
 T=\tau_f-\tau_0\le1.88,\qquad 0.47\le k\le0.72,\qquad
 k(\tau_1)-k(\tau_2)\le \tau_2-\tau_1\quad(\tau_2\ge\tau_1).
$$

It suffices to have gap mass $m\ge2$. This follows from much coarser source measurements than a bulk mass profile. Start at $s=1.8$, $m_s=8$, assume $|y|=|ds/du|\le0.1$ to emitter age $0.516$, and require nonnegative net power $L$ and normal pressure $P_s$ with

$$
 F=\int L\,du\le0.54,\qquad J=\int s^3 P_s\,du\le0.54.
$$

Then $s<2$. While $m_s\ge2$, the junction relation $b^2=1+s^2+y^2-m_s/s^2$ gives $|b|\le\sqrt{5.01}$. Integrating $m_s'=-4(bL+ys^3P_s)$ gives $m_s\ge 8-4(0.54)(\sqrt{5.01}+0.1)>2.94$, precluding a first fall to 2. The radial constraint $m_r\ge0$ extends the lower bound across the gap.

## The sign of crossing contributions

Adopt the [inverse radius coordinates](../HDBLAST_BACKSCATTER_20261230/front.md) with a lapse that can depend on radius. Put $z=1/r$, $dU=a_R\,du$, $A=a/a_R$, $D=1+z^2-mz^4$, and $f=z-2mz^3$. Here $a_R$ is the lapse at the receiver. For a ray with angular momentum magnitude $\ell>0$ and covariant momentum $P=p_z>0$ set $\lambda=\ell/P$. A dot denotes differentiation along this ray in $U$. At its location let each passing stream contribute $B_i=r^3 T_{rr,i}\ge0$ in the original $(u,r)$ coordinates, with $\lambda_i$ defined in the same way. Include inward radial particles with $\lambda_i=0$. The separately conserved outward radial power is $L_+\ge0$. Sums can be replaced by integrals.

The [radial constraints](evolution.md) give $a_r/a=2\sum_i B_i/r^2$ and $m_r=2z^{-2}\sum_i B_i(D+\lambda_i^2)$, so $A\le1$. The null Hamiltonian in $U$ is $A(DP+\ell^2/P)/2$. Hamilton's equations and the mass equation give

$$
\begin{aligned}
 \dot z&=A(D-\lambda^2)/2,\\
 \frac{d\log\lambda}{dU}
 &=\tfrac12[(AD)_z+A_z\lambda^2]
 = A\left[f+\sum_i B_i(\lambda_i^2-\lambda^2)\right],\\
 \dot m&=-4L_+/(a a_R)
    + A z^{-4}\sum_i B_i(D+\lambda_i^2)(\lambda^2-\lambda_i^2).
\end{aligned}
$$

Indeed in the mass equation each stream contributes $a B_i(h^2-q_i^2)$ at fixed radius per unit $u$, where $q_i=\lambda_i^2/z^2$. Adding the radial derivative times $dr/du=a(\lambda^2/z^2-h)/2$ gives the displayed transport term.

The sign in the angle equation alone is indefinite. Instead use the radial momentum per angular momentum, $w=p^r/\ell=(\lambda^2-D)/(2\lambda)$. Substitution of $\dot D=2f\dot z-z^4\dot m$ yields

$$
 \boxed{\dot w=A f\lambda -
 \frac{A\sum_i B_i(\lambda_i^2-\lambda^2)^2+4z^4 L_+/(a a_R)}
 {2\lambda}.}
$$

Every crossing term has the favorable sign. No ordering of emission times or directions was used. This computation does require the indicated stress moments to exist. It makes no claim about continuation through a singular layer.

## From radial momentum to local energy

Label the ray by the receiver clock on the same outgoing light cone. Then $dU/d\tau=1/[R(\sigma+k)]$. From $m\ge2$ we have $D\le M=1+1/8$ and $f\le\max_{z\ge0}(z-4z^3)=2/(3\sqrt{12})$. Since $\lambda=w+\sqrt{w^2+D}$,

$$
 \frac{dw}{d\tau}\le g(2[w]_++\sqrt M),\qquad
 g=\frac{2/(3\sqrt{12})}{2(9/8+0.47)}.
$$

At either receiver event write the signed normal speed as $\tanh\eta$, positive toward increasing radius. Projection on the wall velocity and outward unit normal gives

$$
 p^r=E R(k+\sigma\tanh\eta),\qquad
 \ell=E R/\cosh\eta,\qquad w=k\cosh\eta+\sigma\sinh\eta .
$$

Thus initially $w\le k_{\rm leave}$ because $\eta\le0$ and $\sigma>k$. At recapture $\eta\ge0$, so $w\ge k_{\rm hit}+(9/8)\eta_{\rm hit}$. Radial inward particles stay inward in the untrapped gap and cannot make such a trip.

Compare with the positive solution to $W'=g(2W+\sqrt M)$ starting at $k_{\rm leave}$. Convexity of the exponential on $[0,1.88]$ gives

$$
 w_{\rm hit}-k_{\rm leave}
 \le (0.72+\sqrt M/2)(e^{2gd}-1)
 \le 0.17d.
$$

Consequently $(9/8)\eta_{\rm hit}\le \min(d,0.25)+0.17d$. In squaring this bound use $1.17d$ for one factor and $0.25+0.17(1.88)$ for the other. Conservation of $\ell$ and $\log\cosh x\le x^2/2$ imply

$$
 \log\frac{E_{\rm hit}}{E_{\rm leave}}
 =-\int_{\rm leave}^{\rm hit} k\,d\tau+
 \log\frac{\cosh\eta_{\rm hit}}{\cosh\eta_{\rm leave}}
 \le \left[-0.47+\frac{1.17(0.25+0.17\cdot1.88)}{2(9/8)^2}\right]d
 <-0.20d
$$

for $d>0$. The constants were chosen after examining the records. Slower expansion, a rapid drop in $k$, or a smaller mass can require a different comparison.

## Counting deposits once per emitter passage

Assume an initially empty gap and transparent radial outward transport. At the emitter let $H$ be returning power, immediately redirected radially along with fresh power $L$. As before, the outgoing load and nonnegative inbound pressure give $\int H\,du\le J-F$. Assume instantaneous passive receiver reflection with no stored energy released into the gap. Each fresh cohort at $u$ carries charge $Q(u)\,du\ge0$ and arrives with energy $L(u)\,du/C(u)$, where $C=d\tau/du>0$. Within that cohort require a common charge per initial energy. At each split, absorption and reflection divide the parent packet's current energy and charge in the same proportions. Propagation conserves charge. A rule that redistributes charge independently among outgoing directions need not obey this assumption.

Follow each cohort until the next emitter visit or the deadline. Let $\alpha(u)$ denote the fraction of its original packet weight ultimately absorbed during that interval. Count a reflected part again only through its surviving weight. By the energy bound every absorbed part contributes at most its share of the original energy, however many times it revisits the receiver. For an unbounded number of visits take increasing limits of the nonnegative deposits, with no additional release at an accumulation point. Thus the fresh contribution is at most $\int\alpha L/C\,du$, and one-face deposited charge $W\ge\int\alpha Q\,du$. The same energy argument bounds all deposits credited to reprocessed launches by $\int H/C\,du$. An emitter visit ends one accounting interval and starts another.

With $E$ the net deposit on both faces and $c=\inf C>0$, this proves for every price $p\ge0$

$$
 \frac E2\le pW+\int[L/C-pQ]_+\,du+\frac{J-F}{c}.
$$

The effective $\alpha$ can depend on the entire trajectory. A constant microscopic reflection fraction does not make it constant. Only the variable-absorption test carries over here.

## Numerical control

Run **python3 -IB recapture.py** with the earlier study alongside this directory. As an algebraic control the code differentiates $p^r/\ell$ in the original coordinates with zero, one and three streams at five ray angles and compares with the square formula. In the [nine raw-record summaries](recapture.csv) the largest sampled $|y|$ is below 0.0211, the lowest $m_s$ exceeds 4.816, $k$ ranges from 0.47835 to 0.71808 rounded outward, and the largest adjacent drop in $k$ per unit receiver time is below 0.750. The script separately estimates $k$ from slopes of $\log R$ in the [517-node records](../HDBLAST_BACKSCATTER_20261230/targets.csv), and checks the charge bound at the earlier fixed price 24 from the [reduced source table](../HDBLAST_BACKSCATTER_20261230/budgets.csv). Its ceiling divided by $E/2$ differs by less than 0.00003 from each [full result](../HDBLAST_BACKSCATTER_20261230/charge.csv).

To regenerate the extrema, follow the [raw data instructions](../HDBLAST_STREAMS_20261230/checks.md) and run **python3 -IB recapture.py RAW_DIRECTORY OUTPUT_DIRECTORY** with an existing output directory. The full diagnostics supply $y,k,\tau$ and $m_s=s^2(1+s^2+y^2-b^2)$. The decline column uses adjacent secants in $\tau$.

These are sampled checks on simulated waves. They give no certified bounds between samples, particularly on the rate of decline of $k$. The continuum result is conditional on those bounds for the candidate particle history, the specified gravitational and boundary laws and the packet assumptions. Agreement with endpoints alone does not impose them.

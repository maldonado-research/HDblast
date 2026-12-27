# Interference from one thermal input

[Study](../README.md) · [Rational checks](check.py) · [Earlier programmed input](../../HDBLAST_RETURN_PATHS_20261227/shared.md) · [Opposite-order paths](../cascade/README.md)

**A thermal wave split into two paths can interfere with itself.** With the fixed filters below, over 99.16% of the fresh power reaches the common port for the full stationary thermal spectrum at each direction. Less than 0.0021% reaches the difference port. No programmed input phase is needed. However, the two paths carry slightly different mean powers. Their ordering reverses between two temperatures, so a single fixed splitting ratio cannot keep the powers exactly equal at both.

This is a stationary transfer calculation. It assumes the row response across the entire spectrum, an ideal dispersionless return inside the shell, no other hot inputs and negligible splitter and combiner storage. Frequencies are in inverse source proper time with light speed and the anti-de Sitter radius set to one. It does not construct the angular aperture, demonstrate launch from empty or establish a thermal plasma.

## What the random phases do

A unitary balanced splitter divides one stationary thermal field and a vacuum port. If the thermal annihilation amplitude at one frequency is $A$ and the vacuum amplitude is $V$, the two inputs to the paths are $(A+V)/\sqrt2$ and $(A-V)/\sqrt2$. In normally ordered powers the two diagonal terms and the cross term all equal half the incident spectral power. The vacuum terms are needed for the operator commutators. A classical complex field with the same thermal spectral density gives the same mean excess powers.

Let $t_i$ be the amplitude transfers, $\eta_i=|t_i|^2$ and $\eta_\pm$ the outgoing power fractions after an equal sum and difference combiner. Then
$$
\eta_\pm=|t_1\pm t_2|^2/4,\qquad
\eta_++\eta_-=(\eta_1+\eta_2)/2.
$$
For a stationary input these expressions are integrated against its spectral power, with each frequency counted once. In time this includes the full autocovariance of delayed copies by Fourier transformation. Independent thermal inputs of the same individual powers would give zero cross term and equal mean powers in the two output ports. No assumption about absolute phase or coherent displacement is needed.

## One path and its energy

Take the [row and feedback mixer](../../HDBLAST_RETURN_PATHS_20261227/launch.md) with center $\Omega=1000$, flight time $\Delta=2\times10^{-10}$, amplitude retention $\lambda=0.9999$ at the end of the flight and no extra phase setting. For source angular frequency $\omega>0$ put
$$
 v=\omega\Delta,\quad \delta=\omega-\Omega,\quad P=1-\lambda e^{-iv},\quad
 k=30.25,\quad l=27.5,\quad j=2.5.
$$
Write $T_i=0.00016,0.00032$ for the lifetimes, $\gamma_i=j/T_i$ and $m_i=\gamma_i/(\gamma_i+i\delta)=M_i-iN_i$. Thus $M_i=|m_i|^2$. The steady inverse of the row gives state $m_i y$ and return $(5.5-5m_i)y$ for transmitted amplitude $y$, absorbing a common minus sign. Hence
$$
 A_i=1/t_i=1+kP+(j-lP)m_i .
$$
The isolated row is passive and the return multiplier has modulus at most $11\lambda/(5\sqrt5)<1$ on the real frequency axis. The delayed field sum converges, and $\eta_i\le1$ by energy conservation. Per unit fresh power into that path, the stored energy and the dissipated line power are
$$
 B_i=\eta_i[T_i M_i+\Delta(k-30M_i)],\qquad
 L_i=(1-\lambda^2)\eta_i(k-30M_i)<0.00605 .
$$
The identity $|5.5-5m_i|^2=k-30M_i$ counts the entire return during the flight. The unused mixer power is $1-\eta_i-L_i\ge0$. The balanced pair stores $(B_1+B_2)/2$ per unit fresh power. A separate pressure law and a destination for the unused outputs are required in a shell calculation.

## Bounds for any spectrum in the retained band

Expanding the inverse and using $2\operatorname{Re}P=1-\lambda^2+|P|^2$ gives
$$
 |A_i|^2=1+k(1-\lambda^2)+k(k+1)|P|^2+C M_i-206.25\operatorname{Im}(P)N_i,
 \qquad C=11.25-41.25\operatorname{Re}P-907.5|P|^2 .
$$
Write $a=\gamma_1=15625$ and $b=\gamma_2=7812.5$. The inequalities
$$
 |P|^2\le (1-\lambda)^2+\lambda v^2,\qquad
 M_i\le(\gamma_i^2+\Omega^2)/\omega^2
$$
follow from $2(1-\cos v)\le v^2$ and Cauchy–Schwarz applied to $\omega=\delta+\Omega$. When $\omega\ge\Omega$ and $v\le\pi$ the last cross term in the expansion is nonpositive. Therefore
$$
 \eta_i\ge 1/(1+e_i),\qquad e_i=0.00606+945.313 v^2+11.25(\gamma_i^2+\Omega^2)/\omega^2 .
$$
For **all** positive frequencies $1-\eta_i\le e_i$, since outside that interval $e_i>1$.

For the difference port use $|t_1-t_2|\le |j-lP||m_1-m_2|$. Subtraction gives $|m_1-m_2|^2\le(a-b)^2/(a^2+\delta^2)$ and $|j-lP|^2\le j^2+687.5|P|^2$. Thus
$$
 \eta_-\le \frac{(a-b)^2(1+\Omega^2/a^2)}4
 \left[\frac{j^2+687.5(1-\lambda)^2}{\omega^2}+687.5\Delta^2\right].
$$

On $680000\le\omega\le22560000$ the maximum of each $e_i$ is at an endpoint by convexity. Each $\eta_i>0.9753$, $\eta_-<0.00021$, $\eta_+>0.975$ and $B_i<9.1\times10^{-8}$. The principal relative phase between the two transfers has magnitude below 0.03 radians since $\eta_-\ge |t_1t_2|\sin^2[(\arg t_1-\arg t_2)/2]$. These inequalities hold for each carrier. The efficiency and storage bounds therefore hold for arbitrary nonnegative spectral weighting in this band.

## The entire thermal spectrum

At fixed $10^{-8}\le q=\sin^3\theta\le1$ and $680000\le\Theta\le1410000$ use the [spherical mode count](../../HDBLAST_THERMAL_BANDS_20261226/modes.md),
$$
 h=(1.8\Theta q^{1/3})^{-1}<0.0005,\quad x_n=h\sqrt{n^2-1}=\omega_n/\Theta,\quad
 Z=h\sum_{n\ge2}[F_4(x_n)+h^2 F_2(x_n)],\quad F_p(x)=\frac{x^p}{e^x-1}.
$$
The monopole is excluded. Multiplicity is included. Write $\langle\cdot\rangle$ for expectation using the summands divided by $Z$. Continuous normal frequency at fixed degree induces these samples per $dq$. The incident power per $dq$ is $800(\Theta/10^6)^5Z/I_4$, where $I_p=\int_0^\infty F_p=p!\zeta(p+1)$ for integers $p>0$.

Every sample is inside $[(n-1)h,nh]$. A sum over complete cells differs from the corresponding integral by at most $h$ times total variation. For $p=2,4,6$ the functions are unimodal with maxima below $2,5,720$ respectively. The exponential series suffices for 2 and 6. For 4 the positive maximum occurs at $x_*=4(1-e^{-x_*})>3.92$, giving $x_*^3(4-x_*)<5$. Summing the first 40 zeta terms and bounding the remainder by the integral from 40 gives
$$
 I_4-10h-h^4/4\le Z\le I_4+10h+h^2(I_2+4h),
 \qquad 0.99979<Z/I_4<1.00021.
$$
Here the omitted initial cell costs at most $h^4/4$. For the decreasing $F_0$, use $h\sum_{n\ge2}F_0(x_n)\le h F_0(h)+\int_h^\infty F_0\le1+2/h$. Thus
$$
 \langle x^2\rangle\le [I_6+1440h+h^2(I_4+10h)]/Z<29.4,\quad
 \langle x^{-2}\rangle\le [I_2+4h+h^2+2h]/Z<0.097 .
$$
Substitute these moments into $e_i$, the difference bound and $B_i\le T_i M_i+k\Delta$. The resulting loss bounds are convex in $\Theta^2$, so checking the two endpoint temperatures suffices. The [rational checker](check.py) gives
$$
 \langle1-\eta_i\rangle<0.00841,\quad
 \langle2-\eta_1-\eta_2\rangle<0.01671,\quad
 \langle\eta_-\rangle<0.000021,\quad
 \langle\eta_+\rangle>0.9916,\quad
 \langle(B_1+B_2)/2\rangle<1.23\times10^{-8}.
$$
These estimates use the full hot spectrum. Applying a frequency-dependent input filter changes the normalized moments. For a passive attenuation one may still upper-bound the **absolute** loss or storage by the corresponding unfiltered integral.

## A fixed splitter cannot keep both branches balanced

The following sign tests compare the two efficiencies **before** recombination. Define
$$
 Q=206.25\lambda\sin v\,(N_1-N_2),\qquad
 \alpha=206.25\lambda\Delta(a-b),\qquad
 D=(a^2+\delta^2)(b^2+\delta^2).
$$
Then
$$
 \eta_1-\eta_2=\eta_1\eta_2[Q-C(M_1-M_2)],\quad
 N_1-N_2=(a-b)\delta(\delta^2-ab)/D,\quad
 M_1-M_2=(a^2-b^2)\delta^2/D .
$$
For $\delta\ge\sqrt{ab}$ use $|N_1-N_2|\le(a-b)/\delta$ and $\omega/\delta<1.091$. Otherwise both $N_i$ have the same sign and magnitude at most $1/2$ and $\omega<12100$. Thus $|Q|\le1.091\alpha$. Also $11.24-928.125v^2\le C\le11.25$ by the expression for $P$ above. The possible positive correction $928.125v^2(M_1-M_2)$ is at most $928.125\Delta^2(a^2+\Omega^2)$.

Use $0.4\le x\le12$ as a central interval. Complete cells inside it give $\langle{\bf1}_{\rm central}\rangle>0.98$ and $\langle x^{-2}{\bf1}_{\rm central}\rangle>2.31/25.1$. To reproduce these lower bounds, subtract from $I_p$ the low tail $0.4^p/p$, the high tail $p!\sum_{i=0}^p12^i/i!/(e^{12}-1)$ and $4h\max F_p$ for endpoint and variation errors. Use $p=4,2$ respectively and $Z<25.1$.

Let $r=0.4\Theta-\Omega$, $d_*=(1+a^2/r^2)(1+b^2/r^2)$ and $H$ be the product of the two lower bounds $1/(1+\max e_i)$ over the central interval. There $\eta_1\eta_2\ge H$ and $D/\delta^4\le d_*$. At $\Theta=680000$, keep the negative term on this central interval using $\delta\le\omega$,
$$
 \langle\eta_1-\eta_2\rangle
 \le 1.091\alpha+928.125\Delta^2(a^2+\Omega^2)
 -\frac{11.24(a^2-b^2)H}{d_*\Theta^2}\frac{2.31}{25.1}<-0.00003 .
$$
At $\Theta=1350000$ instead bound $Q$ below on the central interval with $\sin v\ge v(1-v^2/6)$ and $\omega/\delta\ge1$. Bound the negative term everywhere by $11.25 M_1$,
$$
 \langle\eta_1-\eta_2\rangle
 \ge\frac{0.98H\alpha}{d_*}
 \left[1-\frac{(12\Theta\Delta)^2}{6}\right]\left(1-\frac{ab}{r^2}\right)
 -0.02(1.091\alpha)-\frac{11.25(a^2+\Omega^2)}{\Theta^2}(0.097)>0.00015 .
$$
A splitter feeding fraction $\beta$ to the fast branch would need $\beta=\langle\eta_2\rangle/\langle\eta_1+\eta_2\rangle$ for equality of the two integrated powers. The signs force $\beta$ onto opposite sides of one half. The temperatures are two test inputs within the stated range, with no inference that both occur along a given trajectory. Different spectral weights require their own balance test.

## Phase errors

At the final combiner, a relative phase offset bounded by $s$ radians at every frequency gives $\sqrt{\langle\eta_-\rangle_{\rm changed}}\le\sqrt{\langle\eta_-\rangle}+s/2$ by the triangle inequality in the weighted norm. For $s=0.19$ the difference fraction stays below 1% of fresh power. For a symmetric random offset independent of the field with the same law across frequencies, write $c_\phi=\mathbb E[\cos\phi]$. The mean difference fraction becomes
$$
 c_\phi\langle\eta_-\rangle+(1-c_\phi)\langle\eta_1+\eta_2\rangle/4 .
$$
A uniform random phase destroys the advantage. Gaussian offsets of variance $\sigma^2$ give $c_\phi=e^{-\sigma^2/2}$.

A phase shift **inside** either feedback loop acts every trip. For static shifts bounded by $s$ per frequency and path, $|\delta A_i|\le k s$ since $|k-lm_i|^2=k^2-l(2k-l)M_i\le k^2$. Passivity gives $|\delta t_i|\le k s$ and $|t_i^{\rm new}|\ge |t_i|/(1+ks)$. Consequently the common fraction is at least
$$
 (1-0.01671/2)/(1+ks)^2-(0.00459+ks)^2 ,
$$
which exceeds 0.933 for $s=0.001$. This is a sufficient tolerance for stationary perturbations. Phase fluctuations within a flight can mix frequencies and require time-dependent evolution.

Run **python3 -IB check.py** with the standard library. The checker uses rational arithmetic. Numerical printouts are for orientation.

# Extra pairs after both interactions switch off

[Rational checks](pulse.py) · [Two-family model and remainder proof](https://github.com/maldonado-research/HDblast/blob/f6a36f178df5d0705755c448b199c3a056e80a5c/research/HDBLAST_WINDOW_20261215/scattering.md)

**A positive change in the final count survives a gradual turn-off.** For either family of momentum profiles, at quarter filling and sufficiently weak coupling, the whole band $3/4\le |\Delta|T/(2\pi)\le5/4$ gives more net converted pairs with reversible scattering than without it. The band includes detunings where the leading production amplitude is nonzero. The result compares two externally driven systems. The pulse can do work and the calculation establishes no spontaneous decay or cosmological heating rate.

## Setup and coefficient

Use the linked model with production operator $A$, unit-strength scattering $S$, count $N$, initial donor filling $f$ and empty daughters. For $0\le t\le T$ take

$$
 H(t)=\Delta N+\gamma g(t/T)(A+A^\dagger+S),\qquad
 g(u)=\sin^2(\pi u).
$$

Set $g=0$ outside the pulse. Both couplings and their first derivatives vanish at the ends. The subsequent free evolution preserves $N$. Let $\delta Y$ be the difference in final mean counts, with minus without $S$, divided by the expected initial donor number $2fV$. Write $y=|\Delta|T/(2\pi)$, $\tau=2\pi$ and $F(u)=\int_0^u g(a)e^{i\tau ya}\,da$. Changing the sign of the detuning conjugates the phases.

The first term sensitive to scattering requires four production vertices and two scattering vertices. With $s=\gamma T$,

$$
 \delta Y=f s^6 K(y)+O_m(s^8),\qquad
 K(y)=2\operatorname{Re}\int_{0<r<v<1}
 g(r)g(v)F(r)^2\,\overline{F(v)[F(v)-F(1)]}\,dr\,dv.
$$

To see the normalization, fix a donor input $\psi$ and write $w=A^2\psi$. The first two emissions before scattering at $r$ give $-F(r)^2w/2$ after removing $s^2$. In the sixth-order count, factor out $\|Sw\|^2$ and take the real part of the integral over $r<v$ with weight $g(r)g(v)F(r)^2$. Three contributions remain.

| Term | Remaining factor |
|---|---|
| Probability of two redirected particles, including their count | $\overline{F(v)^2}$ |
| Interference after scattering back into the original pair sector | $-\overline{F(1)^2}$ |
| Interference after one further recombination at a time later than $v$ | $\overline{F(1)[F(1)-F(v)]}$ |

The last line uses $\langle A\psi,A^\dagger S^2 w\rangle=\|Sw\|^2$. As in the linked calculation, the holes and spectator bosons fix both incoming momenta, the squared scattering amplitudes sum to $1/V$, and $\mathbb E\|Sw\|^2/(2fV)=2f$. Adding the three terms gives $K$. On resonance the substitution $u\mapsto\int_0^u g$ gives $K(0)=-(1/2)^6/45=-1/2880$.

## Fourier zeros and sign intervals

Here $F(1)=(1-e^{i\tau y})/[2i\tau y(y^2-1)]$ with removable values. The first positive zero is $y=2$, compared with $y=1$ for a constant envelope. At any zero the integral becomes $\left|\int_0^1g F^2\right|^2$ by reflection of the integration triangle. At $y=2$, $F(u)=(1-e^{i\tau u})^3/(12i\tau)$, giving $K(2)=1/(72^2\tau^4)\simeq1.23770\times10^{-7}$. For integer $n\ge3$ all nonconstant harmonics in $F^2$ have frequency at least two, so $K(n)=1/[4\tau^4(2n(n^2-1))^4]$.

At $y=1$ the endpoint amplitude is $-1/4$. Integrating the three harmonics of $F'$ gives

$$
 K(1)=-\frac1{46080}+\frac{55}{18432\tau^2}
 +\frac{89201}{1382400\tau^4}\simeq9.52843\times10^{-5}.
$$

There are exactly three zeros of $K$ on $0\le y\le4$. The signs away from them, from left to right, are $-,+,-,+$. The [check](pulse.py) isolates one simple zero in each interval

$$
 (0.59339650,0.59339651),\quad
 (2.03493080,2.03493081),\quad
 (2.98500910,2.98500911).
$$

These intervals concern the sixth coefficient. Higher orders can shift a zero of the full count.

## Finite coupling and averages

For $f=1/4$ set $t_*=1/2500$ in B and $1/40000$ in F. The linked graph and tree bounds sum **absolute** contributions from order eight up at $t_*$ to less than $0.004068\,t_*^6$. The constant detuning contributes unit phases, independent of momentum. Each ordered integral of $j$ identical envelopes has volume $(1/2)^j/j!$. Hence for $0<|s|\le2t_*$,

$$
 \left|\frac{\delta Y}{s^6}-\frac{K(y)}4\right|
 \le \frac{0.004068}{64}\left(\frac{|s|}{2t_*}\right)^2 .
$$

This bound holds in every allowed box and its fixed-density limit by the same summable bounds on the momentum sums. On $[3/4,5/4]$ the check gives $K>0.000056$. Consequently $\delta Y>0.000005\,s^6$ for $0<|s|\le0.75t_*$. At $y=2$ we get $\delta Y>1.6\times10^{-8}s^6$ for $0<|s|\le0.03t_*$. These are sufficient small-coupling bounds.

**An infinitely differentiable turn-off also works.** The pulse extended by zero is $C^1$. Multiply it by a smooth cutoff between zero and one, equal to one on $[0.01,0.99]$ and vanishing near the ends. For this smaller envelope $\tilde g$, expand $F(v)-F(1)$ as a negative integral over $[v,1]$. The resulting six factors of the envelope multiply a phase of modulus one. Their product decreases, so the absolute change in $K$ is bounded by the change in its resonant mass,

$$
 |K_{\tilde g}-K_g|\le\frac{(\int g)^6-(\int\tilde g)^6}{45}
 \le\frac{\|g-\tilde g\|_1}{240}
 \le\frac{2\pi^2\,10^{-6}}{720}<2.8\times10^{-8}.
$$

The last estimate uses $\sin^2(\pi u)\le\pi^2u^2$ near the left end and symmetry at the right. The absolute higher-order bound still holds. Both positive signs therefore survive on the stated coupling intervals, even though the Fourier zeros can move.

Uniformly averaging over the same values of $y$ can give opposite signs depending on what varies. With fixed duration, vary detuning and average $K$. With fixed nonzero detuning, vary pulse duration and average $(y/y_{\rm mid})^6 K(y)$, using the midpoint duration $T_{\rm mid}$ as the reference time. Keep the peak $\gamma$ fixed. Entries give the sixth coefficient after removing $f(\gamma T_{\rm ref})^6$, rounded.

| Uniform $y$ range | Fixed duration | Fixed detuning |
|---|---:|---:|
| $[0,2]$ | $-3.03860\times10^{-5}$ | $+8.39876\times10^{-5}$ |
| $[7/4,9/4]$ | $+6.65567\times10^{-7}$ | $+3.33538\times10^{-7}$ |
| $[1,3]$ | $+1.58013\times10^{-5}$ | $+1.15418\times10^{-6}$ |
| $[2,3]$ | $-5.24483\times10^{-8}$ | $-3.26193\times10^{-8}$ |
| $[0,4]$ | $-1.52060\times10^{-5}$ | $+6.28383\times10^{-7}$ |

For $[0,2]$ the opposite signs also hold for the full mean when $0<|\gamma|T_{\rm ref}\le t_*/8$. In the duration average the error bound acquires the factor $\mathbb E[y^8]=256/9$. Varying duration here changes the pulse itself. Waiting longer after a given pulse leaves its count unchanged.

## How the certificate works

Run `python3 -I -B pulse.py`. Only displayed decimals use floating point.

1. **Samples.** On each quarter-cycle use 32 equally spaced cell centers, so $y=j/D$ with $D=256$ and $j$ odd. Write $L=i\tau F$ as a sum of exponentials by integrating the three harmonics. For $P=gL^2$ and $B=g\overline L$, compute $\tau^4 K=|\int P|^2-2\operatorname{Re}[\overline{L(1)}\int_{r<v} P(r)B(v)]$. The script integrates each exponential exactly as a formula, including all zero-frequency cases.
2. **Arithmetic.** Machin's formula brackets $\tau$ to $10^{-80}$. Integer Horner evaluation of the degree-100 exponential on $[-\pi,\pi]$ adds at most $2e^\pi10^{-80}$ from per-step rounding and less than $10^{-80}$ from the Taylor tail. Allow $\delta=10^{-76}$ for each endpoint phase and for $\tau$. Nonzero reciprocal frequencies cost at most $D$, so single and triangle integrals have errors below $3D\delta$ and $10D^2\delta$ by substitution. The absolute coefficient sums for $L,P,B$ are at most $2D,(2D)^2,2D$. Allowing $1000(2D)^4D^2\delta$ for the sample and rounding to $10^{-60}$ gives error below $10^{-52}$.
3. **Interpolation.** In local coordinates $x=4y-m$ on cell $m$, each derivative of order $j$ is bounded by $\pi^j/2880$. Indeed expanding the four $F$ factors gives a phase proportional to $a+b-c-d$ of magnitude at most two before the factor $\tau$, and absolute mass $-K(0)$. For $N=32$, the interpolation remainder is at most $R=\pi^N/(2880N!)$ since the nodal product has magnitude at most one. Its derivative is bounded by $(N+4)R$ by differentiating the product and the simplex integral for the divided difference. The Lagrange basis has summed absolute bound $(2N)^{N-1}/(N-1)!$ from the node spacings, with a further factor $N-1$ for derivatives. Including sample errors gives bounds $10^{-21}$ for the value and $10^{-18}$ for the local derivative.
4. **Signs and integrals.** Convert the rational interpolants to Bernstein form. The coefficients enclose each polynomial's range. Bisect ambiguous intervals, then verify opposite endpoint signs and a strict derivative sign on every surviving bracket. Integrate the interpolants and duration weights with the beta integral, allowing up to $64$ times the value error for duration averages.

# Matching power and normal stress with an outgoing scalar load

[Study](../README.md) · [Rational checks](check.py) · [Earlier filter and shell formulas](../../HDBLAST_THERMAL_ROUTING_20261227/beam.md)

**The passive guide preserves three stationary fits.** At every separately frozen source age from 0.10001 through 0.52 we can deliver both prescribed moments and pay the filter's energy cost in either orientation with a cutoff, or in the forward orientation without one. Reversal without a cutoff costs more than the pressure law permits throughout this interval, even after retuning. The table gives conservative bounds in source time units.

| Active indices | Forward $B/J$ | Reversed $B/J$ |
|---|---:|---:|
| $2\le n\le1300000$ | below 0.000030 | below 0.000237 |
| All $n\ge2$ | below 0.000200 | above 0.00108 required |

The positive bounds apply to the fits constructed here. The exclusion applies for every width in $1.06\le Q/f\le1.40$. The argument assumes a straight semi-infinite scalar guide at fixed areal radius, balanced internal momentum and the earlier stress law. It neither solves for an evolving self-gravitating exterior nor establishes a physical support for the filter. A stationary guide carries energy to arbitrarily large distance. Its inventory is external to the shell. A propagating scalar field need not be a thermal plasma.

## Source and load

Use the [routing calculation](../../HDBLAST_THERMAL_ROUTING_20261227/beam.md) for the reference density $\Sigma$, power per area $J$, width $f$, normal momentum $J(1-d)$ and junction coefficient $K$. The internal radiation density $B$ has pressure $B/3$. The work and material densities must satisfy
$$
 V=KJd-B/3\ge5\times10^{-6},\qquad U=\Sigma-KJd-2B/3 .
$$
Hence $0.00024347<B_{\max}/J<0.00086$. Set $e=1.8$, $\Sigma_r=0.10278215$, $\Theta=10^6\sqrt{U/\Sigma_r}$, $C_U=800(U/\Sigma_r)^{5/2}$, $C_\Sigma=800(\Sigma/\Sigma_r)^{5/2}$, $f=1.01J/C_\Sigma$, $\lambda=Q/f$, $r=Q^{1/3}$ and $M=e\Theta r$. For every allowed inventory and width we have
$$
 U/\Sigma>0.998,\quad C_U/C_\Sigma>0.995,\quad
 1.02\times10^6<\Theta<1.41\times10^6,\quad
 0.0375<r<0.068,\quad 92000<M<123000 .
$$
On $0\le B/J\le0.000240$ the first two lower bounds improve to 0.9985 and 0.996. The [checker](check.py) uses $J/\Sigma=g-8\Sigma<1.7$, $K<0.22$, $d<0.0013$ and
$$
 M^3=(e10^6)^3\Sigma_r(1.01/800)\lambda(g-8\Sigma)(U/\Sigma)^{3/2},\qquad
 g=3\sqrt{1+e^2}/e-e/\sqrt{1+e^2}.
$$

At degree $n-1$ let $\mu=\sqrt{n^2-1}/e$, $\omega_c=\mu/r$, $u=\omega/\omega_c$, $x=\omega/\Theta$, $q=(\mu/\omega)^3$, $c=\sqrt{1-q^{2/3}}$, $D=1-c$, $t=q/Q=u^{-3}$. Use the same independent propagating hot drives, vacuum elsewhere, local recovery of unused power and zero storage for inactive degrees. Including the $n^2$ copies per active index, their power measure is
$$
 dP_n=\frac{3C_U n^2 g_0(x)}{I(e\Theta)^3}dx,\qquad
 g_0(x)=x/(\exp x-1),\quad I=24\zeta(5),\qquad \omega\ge\mu .
$$

Take the earlier order-12 lossless filter with $a=(1-\beta)^{1/24}$, $0<\beta\le1$, Laplace frequency $s$ and $z=s/\omega_c$. With $\alpha_j=(j+1/2)\pi/12$,
$$
 P(z)=\prod_{j=0}^{11}(z+\sin\alpha_j-i\cos\alpha_j),\qquad
 S(z)=\frac{1}{P(z)}
 \begin{pmatrix}P(az)&\sqrt\beta\, z^{12}\\
 \sqrt\beta\, z^{12}&-P(-az)\end{pmatrix}.
$$
The through transfer is $T=S_{21}$. Write $R=S_{22}$ forward and $R=S_{11}$ after exchanging the ports. For unit hot input let $b,h$ be the outgoing and returning power waves at the exterior port. The guide velocity is $b+h$ and the traction $b-h$. The outgoing Klein–Gordon solution has traction divided by velocity equal to $\kappa/s$, with $\kappa=\sqrt{s^2+\mu^2}$ chosen to have positive real part for $\Re s>0$. Thus
$$
 \Gamma=(s-\kappa)/(s+\kappa),\qquad b=T/(1-\Gamma R),\qquad h=\Gamma b .
$$

**Causality and the static mode.** In the open right half-plane $\Re(\kappa/s)>0$ since the imaginary parts of $\kappa$ and $s$ have the same sign. Hence $|\Gamma|<1$. Also $|R|\le1$ by losslessness on the axis and stable proper rationality. At every nonzero point of the imaginary axis $|R|<1$ since $|T|>0$, including at the propagation threshold where $\Gamma=1$. At zero $\Gamma=-1+2s/\mu+O(s^2)$ and the reverse $R(0)=1$. Forward,
$$
 R=-1+(1+a)\phi(0)s/\omega_c+O(s^2),\qquad
 \phi(u)=\partial_u\arg P(iu) .
$$
The simple zero of $1-\Gamma R$ is canceled in the forced transfer by $T=O(s^{12})$. The transfers to $b,h$ are bounded analytic in the open right half-plane for each degree, by continuity up to the boundary and bounded limits at infinity. They are causal on finite-energy inputs. The homogeneous forward problem admits a static evanescent displacement with zero velocity, nonzero traction and $h=-b$. We select the driven solution with no preloaded static field. Cancellation in the transfer gives no decay guarantee for an arbitrary initial state.

At $s=i\omega$ above threshold $\Gamma=(1-c)/(1+c)$. Exterior power is $|b|^2-|h|^2=\beta W L$, where
$$
 W=1/(1+t^8),\qquad L=\frac{1-\Gamma^2}{|1-\Gamma R|^2},\qquad c\le L\le1/c .
$$
The bounds follow from the triangle inequality. The momentum flux is $c$ times the power since the axial wavenumber is $\omega c$ and the scalar normal stress is $\tfrac12(|b+h|^2+|b-h|^2-\mu^2|b+h|^2/\omega^2)$. These are mode averages in the same normalization. The two orientations have different $R$, so the loaded powers can differ.

## Controlling the two moments

Define
$$
 m_0=\frac{\sum\int WL\,dP_n}{C_U Q},\qquad
 m_1=\frac{\sum\int 2DWL\,dP_n}{C_U Q^{5/3}},\qquad
 P_{\rm out}=\beta C_U Qm_0,\qquad d_{\rm out}=Q^{2/3}m_1/(2m_0) .
$$
The [earlier density and tail estimates](../../HDBLAST_THERMAL_ROUTING_20261227/beam.md) imply
$$
 0.993<m_0<1.035,\qquad 0.618<m_1<0.653,\qquad
 m_0>1.020\ \text{without truncation}.
$$
Here are the modifications required by the guide.

* On $0.00019\le t\le2$, $q>10^{-8}$, $c>0.9963$. For the full density use the lower factor 0.99979. For the cutoff subtract the missing-degree bounds of the earlier four cells from the two integrals before multiplying by 0.9963. The checker repeats the subtractions, using a degree-25 exponential lower sum.
* Through $t=4$, multiply the earlier unloaded upper bounds 1.028 and 0.648 by 1.0059 since $1/c<1.0059$. For $t>4$ with $q\le1/8$, $1/c<1.16$, $W\le t^{-8}$ and $2D\le2q^{2/3}$. Add $1.16(1.00021)$ times $1/(7\cdot4^7)$ and $6/(19\cdot4^6)$ respectively. Above $q=1/8$ use $W\le(8Q)^8$ and $\int_0^1 dq/c=3\pi/4<3$. Add $3(1.00021)8^8 Q^7$ to the first bound and this quantity times $2/r^2$ to the second. This integrates the apparent singularity at grazing.
* The original angular support still fails. On $1.18\le t\le1.50$ the same 32-cell lower sum now uses $0.9963(0.99979-0.047)W/1.035$. Over 2.4% of the emitted power is beyond $10^{-8}+1.25 f$. Beyond $2f$ less than 1.3% remains by integrating $1.0059(1.00021)t^{-8}/0.993$ from $2/1.40$ and adding the two tail allowances divided by 0.993.

Since $0.7023<2d/f^{2/3}<0.734$, matching the force and power requires $\lambda<1.38$ by the lower bound on $\lambda^{2/3}m_1/m_0$. Matching power then requires $\beta>0.687$ by the upper bound on $1.01\beta\lambda(C_U/C_\Sigma)m_0$. Without a cutoff $\beta<0.921$ follows as well.

## The returning field is coherent

Write $X_1,X_2$ for the two steady filter states produced by separate unit inputs, ordered hot then exterior. Their squared norms in the [stored energy metric](../../HDBLAST_THERMAL_ROUTING_20261227/beam.md) are $E_f,E_r$ forward and $E_r,E_f$ after reversal. For $k=0,2,\ldots,22$ write $c_k=\csc((k+1)\pi/24)$. Then
$$
 \phi(u)=\frac{\sum_k c_k u^k}{1+u^{24}},\qquad
 \omega_c E_{f,r}=\phi(u)\mp(1-\beta W)a\phi(au)
 =\frac{\sum_k c_k(1\mp a^{k+1})u^k}{1+u^{24}} .
$$
The loaded energy per incident power is $E=\|X_1+hX_2\|^2$. Both inputs here come from the same hot amplitude. This expression keeps interference and counts energy inside the filter only.

For $\beta\ge0.687$ the bound $|h|<0.0015\sqrt\beta$ is uniform. For $u\ge0.9$ use $\Gamma/(1-\Gamma)=(r/u)^2/[2c(1+c)]$ with $c>0.997$. For $0.1\le u\le0.9$ take $c>0.73$ and multiply by $\sqrt W\le u^{12}$. For $r\le u\le0.1$ use phase. The coefficients give $7.5<\phi<7.8$ through 0.1. Forward, the combined argument of $P(iu)$ and $P(iau)$ is below 1.56, so $\Re R\le0$. Reverse, $\arg R=-\delta$ with
$$
 7.5(0.045)(0.0375)<\delta=\int_{au}^u\phi(v)\,dv<0.78
$$
because $a<0.955$. Hence $|1-\Gamma R|\ge\sin\delta>0.01$ and $|h|/\sqrt\beta\le100u^{12}$ even at threshold.

Apply $E\le1.01\|X_1\|^2+101|h|^2\|X_2\|^2$ with $\omega_c E_f\le\beta\phi$, $\omega_c E_r\le2\phi$. This gives $F=\omega_c E/\beta$ bounded forward by $1.011\phi$. Its constant numerator coefficient in this upper bound can be reduced from $1.011 c_0$ to $0.14c_0$ for $\beta\le0.96$ or $0.111c_0$ for $\beta\le0.90$, by using
$$
 1.01(1-a)/(1-a^{24})+202(0.0015)^2
$$
as its multiplier, with $a>0.87$ or $a>0.90$ respectively. In reverse we use $\omega_c E\le2.021\phi$ directly.

## Filter inventory

With $I_j=j!\zeta(j+1)$, define
$$
 H(u)=M^{-3}\sum_n n^2 g_0(u\sqrt{n^2-1}/M),\qquad
 \frac{B_{\rm calc}}{\beta C_U Q}
 =\frac{3}{I\Theta}\int_r^\infty F H\,du .
$$
This follows by changing variables in $\sum\int E\,dP_n$. The [cell estimate for all degrees](../../HDBLAST_THERMAL_ROUTING_20261227/beam.md) gives $H\le I_3/u^3+4I_2/(Mu^2)+4I_1/(M^2u)\le6.50\max(1,u^{-3})$.

**With $N=1300000$.** Set $p=N/M$, $\chi=rp=N/(e\Theta)\in(0.512,0.71)$. To bound the constant term on $r\le u\le1$ extend the upper integral of $H$ to infinity. Use $g_0$ decreasing and $g_0(y)\ge1-y/2$ from $\tanh(y/2)\le y/2$. For each $n$ we have
$$
 \int_r^\infty g_0(u\sqrt{n^2-1}/M)\,du
 \le I_1 M/(n-1)-r+(n-1)r^2/(4M).
$$
Use $n^2/(n-1)\le n+2$ and sums of squares and cubes. The resulting upper bound is
$$
 \int_r^\infty H\,du\le
 p^2\left[I_1(1/2+2.5/N)-\chi/3+\chi^2(1+1/N)^2/16\right]<0.669p^2 .
$$
The bracket decreases over the stated interval. For the remaining terms on $[r,1]$ plus all terms on $[1,\infty)$ the integral weighted by $H$ for $\phi$ is below 78. For $k=2$ use $H<945$ through 0.18 by the sum of squares, then $6.50/u^3$, giving $c_2[945(0.18)^3/3+6.50(1.72)]$. For $k\ge4$ use $6.50 c_k/(k-2)$. Above 1 use $\phi(1/v)=v^2\phi(v)$ and $\int_0^\infty\phi=6\pi<19$, giving at most $6.50\sum_k c_k/(k+4)+0.001(19)$.

Finally $\lambda(0.669)c_0p^2/(\Theta/10^6)<854$. Insert $U/\Sigma>0.9985$ and $g>g_l=3(2.059)/e-e/2.059$ into $M^3$ and $\Theta$. The upper expression is proportional to $\lambda^{1/3}\Sigma^{-1/2}(g_l-8\Sigma)^{-2/3}$. It increases in $\lambda$ and is log-convex in $\Sigma$. Evaluate at $\lambda=1.40$ and $\Sigma=0.109,0.1927$. Thus using $C_U Q/J\le1.01\lambda$ gives
$$
 \frac{B_{\rm calc}}{J}
 \le\frac{3(1.01)}{I\,10^6}
 \left[w_0(854)+w_1(1.40)(78)/1.02\right],
$$
where $(w_0,w_1)=(0.14,1.011)$ forward for $\beta\le0.96$, and $(2.021,2.021)$ reverse.

**Without a cutoff, forward.** For $\beta\le0.90$ integrate the reduced constant term against $6.50/u^3$ through 1 and use $1/(\Theta r^2)=e^2\Theta/M^2$. With $m_0>1.020$,
$$
 \frac{B_{\rm calc}}{P_{\rm out}}
 \le\frac{3(6.50)}{I m_0}\left[
 0.111 c_0\frac{e^2\Theta}{2M^2}
 +\frac{1.011}{\Theta}\left(19+3.4c_2+\sum_{k\ge4}\frac{c_k}{k-2}\right)\right]<0.000200 .
$$

**Without a cutoff, reverse.** For any matching solution $\beta<0.921$, $a>0.89$. On $[r,1/4]$ both $\phi(u)$ and $\phi(au)$ lie between 7.1 and 8.3. Thus $\sqrt{\omega_c E_r}>3.66$ and $\sqrt{\omega_c E_f}<3$. Even destructive interference leaves $F>(3.66-0.0015\cdot3)^2/0.921>14.4$. The [lower degree sum](../../HDBLAST_THERMAL_ROUTING_20261227/coherence/uncut.md) gives $H>6.49/u^3$. Hence
$$
 \frac{B_{\rm calc}}{J}>
 \frac{3(14.4)(6.49)(1-16r^2)e}{2I M r m_0}>0.00108 ,
$$
contradicting the reserve.

## Simultaneous matching

The filter changes its transmission under feedback, so tuning one moment at a time need not work. Instead apply the Poincaré–Miranda theorem to a rectangular box. Take $\beta\in[0.687,0.96]$, $\lambda\in[1.06,1.38]$ with a cutoff, and $\beta\in[0.687,0.90]$, $\lambda\in[1.10,1.38]$ without one in the forward orientation. In both use $B/J\in[0,0.000240]$.

1. $P_{\rm out}/J-1$ is negative and positive respectively on the lower and upper $\beta$ faces by the power bounds.
2. $2(d_{\rm out}-d)/f^{2/3}$ has the same sign pattern on the width faces by the moment bounds.
3. $B/J-B_{\rm calc}/J$ has that pattern on the inventory faces with a cutoff. Without a cutoff use $B/J-B_{\rm calc}/P_{\rm out}$, equivalent where power matches.

Continuity follows by integrating in $u$, extending by zero below $r$. The threshold moves through a set of zero measure. The return bound controls the filter states there. The positive minimum of $r$, finite maximum of $M$ and thermal exponential tail give a common summable and integrable envelope even with polynomial degree weights. The three continuous residuals therefore have a common zero. This proves existence separately at each age. It leaves uniqueness, a continuously varying branch, control work, startup and time-dependent stability open.

Run **python3 -IB check.py**. It checks the new inequalities using fractions, alternating sine bounds and the integral test after 40 terms for zeta. The earlier frozen source and hot-density estimates are inputs to these checks.

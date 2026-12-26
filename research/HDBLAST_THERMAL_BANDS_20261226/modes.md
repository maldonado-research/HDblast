# Enough spherical harmonics to feed the shifted band

[Study](README.md) · [Shifted source and scale bounds](shift.md) · [Arithmetic](modes.py) · [Harmonic count](../HDBLAST_JOINT_EMISSION_20261219/radial.md) · [Local entropy law](../HDBLAST_JOINT_EMISSION_20261219/modes.md)

**At every angle of the shifted band, a finite set of harmonics supplies more than 99.94% of the continuum capacity. The prescribed current needs less than 99.8%.** A frequency selection with at most one partially transmitting harmonic degree per angle also passes the local entropy test. The result assumes free scalar ports, continuous normal frequency, geometric optics and ideal instantaneous control. It concerns mean currents and stresses.

## Count channels at a fixed angle

Use the [gradual launch](launch.md) with reference power $K=800$ and the positive angular offset $10^{-8}$ in $q=\sin^3\theta$. Let $D=eR_{\rm AdS}T$ with $e=1.8$ and local material temperature $T$. Write $W=Dq^{1/3}$ and $h=1/W$ in this note. We use $W\ge2000$ throughout, as checked for the shifted band. No estimate here covers $q=0$.

The scalar harmonic of degree $n-1$ has multiplicity $n^2$ and squared tangential momentum $(n^2-1)/D^2$ in thermal units. At fixed $q>0$ its dimensionless frequency is $x_n=h\sqrt{n^2-1}$ for $n\ge2$. The monopole at $q=0$ is blocked. Per mode the outward thermal energy current is proportional to $x\,dx/(\exp x-1)$, and $|dx_n/dq|=x_n/(3q)$. The leading continuum count at frequency $x$ inside the cone is $D^3 q x^3/3$. Differentiating in $q$ shows that the continuum energy current density has the same prefactor times $D^3 I_4/3$, where
$$
 F_k(z)=\frac{z^k}{\exp z-1},\qquad I_k=\int_0^\infty F_k(z)\,dz=k!\,\zeta(k+1).
$$
Thus in units where the continuum energy density per $dq$ is $I_4$, the discrete power available from a set of degrees is
$$
 E=h^3\sum_n\frac{n^2x_n^2}{\exp x_n-1}.
$$
Retain only indices with $1/5+h\le z_n=nh\le24$. Then $1/5<x_n\le24$. Each harmonic degree is treated equally across its multiplet to preserve spherical symmetry.

## Uniform error bounds

For a nonnegative unimodal integrable function $g$, the right endpoint sum $h\sum_{n\ge1}g(nh)$ differs from its integral by at most $h\max g$. Indeed positive and negative errors are each bounded by $h$ times the corresponding total rise or fall. This applies to $F_k$ and $z^k\exp(-z)$, both bounded by $k!$ for positive integer $k$. For $F_k$ the derivative has the sign of $k(1-\exp(-z))-z$. Use $I_1\le2$, $I_2\le3$, $I_3\le8$ and $24<I_4<25.125$, by bounding the zeta tail by an integral after one or two terms.

Write $L=(1/5+h)^4$ and $B_k=\int_{23}^\infty z^k\exp(-z)\,dz$. With $z=z_n$, the summand of $E$ divided by $h$ is at least $F_4(z)-h^2 F_2(z)$ since $x_n\le z$. The discarded low end of the $F_4$ sum costs at most $L$ by $F_4(z)\le z^3$. The discarded high end costs at most $2B_4$ by monotonicity beyond 23. Hence
$$
 E\ge I_4-24h-h^2(I_2+2h)-L-2B_4>0.9994 I_4 .
$$
For an upper bound use $y=(n-1)h\le x_n$ and $y\ge h$. The same summand divided by $h$ is at most
$$
 \frac{(y+h)^4}{\exp y-1}\le F_4(y)+4h F_3(y)+6h^2 F_2(y)+5h^3 F_1(y).
$$
Summing over all positive multiples of $h$ gives $E<25.2$. Taking maxima instead gives power below $0.0121$ per degree including all its copies.

## Local entropy with one partially open degree

For a fully open mode let $m=(\exp x-1)^{-1}$. Its entropy is $xm-\log(1-\exp(-x))$. The excess of temperature times local entropy current over power for the retained set, in the same units, is
$$
 A=h^3\sum_n n^2 x_n[-\log(1-\exp(-x_n))]
 \ \ge\ h\sum_n(z_n^3-hz_n^2)\exp(-z_n)
 \ \ge\ 6-6h-h(2+2h)-L-B_3>5.99 .
$$
Here $z_n-h\le x_n\le z_n$, and the same endpoint and tail estimates apply. Thus $A/E>0.237$. The excess per energy decreases with frequency, as shown by the [single-mode ratio](../HDBLAST_JOINT_EMISSION_20261219/modes.md). Any nonempty lowest-frequency prefix of fully open degrees has excess per energy at least this large.

Let $w$ denote the launch fraction, $C$ the band mean cosine and $\alpha=e(g-8\Sigma)/(6b)$ as in the launch law. The demanded power at each selected $q$ is
$$
 P=I_4\,\frac{w}{1.01[1-\alpha(1-wC)]^{5/2}} .
$$
During launch the fraction increases with $w$ at fixed state since $1-\alpha-3\alpha w C/2>0$ for $\alpha<0.24$. At $w=1$ use $\alpha(1-C)<0.0027$ throughout the comparison. This gives $P<0.998 I_4<E$. Fill the retained degrees in order of frequency to this power, using a common partial transmission $\tau$ on the last degree if needed. For this degree the entropy removed locally per copy is $s(m)-s((1-\tau)m)$ with $s(m)=(1+m)\log(1+m)-m\log m$. Concavity and $s'(m)=x$ give a lower bound $\tau xm$. Thus its excess is nonnegative even accounting for correlations with the returning port.

* At $w\ge1/2$, $P\ge I_4/(2.02)>11$. Fully open degrees carry at least $P-0.0121$. The excess per emitted energy exceeds $0.237(1-0.0121/11)>0.236$, above the required $V'/J<0.16$.
* At $0<w<1/2$, $w'/w=10\pi\cot(5\pi s)>30$ on the initial ramp. With the launch notation $Z=16\Sigma-g-2eJ_0/b$ and $d=1-C$, the sign of $V'$ is that of $Z(1-wC)-(w'/w)C+d'$. It is negative since $|Z|<0.70$, $d<0.0071$ and $|d'|<0.006$ there. Nonnegative excess suffices even if the first degree alone is partially open. At zero power all ports close and $V'=0$.

Run **python3 -IB modes.py** to verify the rational inequalities. The proof uses finite angular multiplicities and continuous frequencies. It does not establish that a finite-time device can resolve and switch the required modes, recover the available work or maintain equilibrium. The hypothesis of local ray transport still needs a wave calculation.

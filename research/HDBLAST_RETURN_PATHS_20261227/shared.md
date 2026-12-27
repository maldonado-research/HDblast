# Can two lifetimes share one thermal carrier?

[Study](README.md) · [Short-line inverse](launch.md) · [Cost of a separate sorter](selective/selector.md)

**Yes for the prescribed envelope calculation, provided the two branches can be recombined coherently.** The sharp alternating frequency assignment is unnecessary in this version. A single incoming random amplitude supplies both branches. The construction recovers the target in one external port and gives a dark second port. It changes the spectral allocation and sets the two branch fields equal just before recombination. It cannot be used where two independent fields are part of the required output.

## Count the heat once

Use the lifetime pair, detuning, delay, loss, swept aperture, carrier frequencies and conservative temperature from the [launch calculation](launch.md). Fix a direction. Write $P_n$ for the full available spectral powers at that temperature, with each harmonic included **once**. Take any fixed real amplitude taper $0\le a(\omega)\le1$ satisfying
$$
 \sum_n a(\omega_n)^2 P_n > 2(0.4745-1/96) C l^{5/2}.
$$
Taking $a=1$ on the retained band follows immediately by adding the two earlier disjoint class estimates. A continuous taper also works, as shown below. In **both** branches set
$$
 \alpha_n=\frac{a(\omega_n)\sqrt{P_n}}{\sqrt{\sum_j a(\omega_j)^2P_j}},\quad
 y_{1n}=y_{2n}=K\alpha_n\sqrt{w/G'} .
$$
Use the same zero extension and the same random multiplier in the two branches for a given copy. The two inverse filters differ through their lifetimes. Denote their required fresh amplitudes by $p_{1n},p_{2n}$. A time-independent taper leaves the logarithmic slope estimate unchanged wherever it is positive. At zeros of the taper the amplitudes and states vanish. Since the normalization sum has doubled its guaranteed minimum, the [same rational bound](launch.py) gives
$$
 |p_{in}|^2<0.995\,a(\omega_n)^2P_n/2
$$
for nonzero weights. Hence even the **sum** is within the one-carrier power allowance. A fixed equal splitter followed by two separately programmed complex attenuations with vacuum partners suffices in the envelope model. In fact, for incoming amplitude $\sqrt{P_n}$, the gains after the splitter are $\sqrt2 p_{in}/\sqrt{P_n}$. Their moduli are at most one. If the actual material supplies more than $P_n$, first attenuate to this reference level. All unused power returns locally.

## Combine both outputs

Apply the orthogonal matrix
$$
 \frac1{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}
$$
to the outward amplitudes. The results are $-\sqrt{2}y_{1n}$ and zero. The summed external power per $dq$ is $2\sum_n |y_{1n}|^2=F$. The two internal paths each carry $F/2$ just before the combiner. The outgoing normal force, the line and state energy bounds, the direct-component warning and the 1% loss exclusion all carry over because they used only the two branch norms and their uniform estimates. In particular the combined output does not gain a factor of two from interference. The orthogonal matrix preserves the norm for every realization.

The relative phase is testable within the model. A common phase error $\phi$ on one outgoing branch gives the fraction $\sin^2(\phi/2)$ of the power in the unwanted port. Independent equal-power branches send half their mean power there. For a tolerance of 1% the common phase error must stay within $2\arcsin(0.1)$ of a multiple of $2\pi$, about 0.2003 radians. These statements assume the two magnitudes stay equal. They give no tolerance for the much larger circulating fields within the two feedback loops.

## Rounding the band edges

Choose a taper zero outside $[680000,22560000]$, one on $[748000,22419000]$, and rising or falling by a half cosine between. At every allowed temperature its plateau covers $1.1\le x=\omega/\Theta\le15.9$. For a fixed direction, $h=(1.8\Theta q^{1/3})^{-1}<0.0005$, $x_n=h\sqrt{n^2-1}$ and $z_n=nh$. In units of $C l^{5/2}/I_4$ the thermal terms are $h[F_4(x_n)+h^2 F_2(x_n)]$, with $F_k(x)=x^k/(e^x-1)$ and $I_4=\int F_4>24$.

Take the complete cells $[z_n-h,z_n]$ in the plateau interval $[1.1,15.9]$. Each sample lies in its own cell. Dropping the positive $F_2$ term, the two endpoint losses and sample errors together are below $2h(5)+10h\le0.01$, using the [maximum and variation](../HDBLAST_THERMAL_RESONANCE_20261227/bank.md) of $F_4$. The lower tail costs at most $1.1^4/4<0.367$. For the upper tail let $b=15.9$. It costs at most
$$
 \frac{b^4+4b^3+12b^2+24b+24}{e^b-1}<0.02 ,
$$
as one can check by keeping terms through degree 24 in the exponential. Thus the retained fraction exceeds $1-0.397/24>0.983$, more than the required $2(0.4745-1/96)<0.929$.

This argument removes a need for independent hot labels in alternating narrow bands. It still grants amplitude and phase programming at fixed harmonic and frequency throughout a changing pulse. Actual temporal modulation produces sidebands, which at fixed degree change direction. Even a smooth prescribed frequency taper does not supply a finite causal realization of a filter. The [two-tone storage limit](selective/selector.md) remains a useful test whenever the physical implementation separates neighboring frequencies. A physical input and its vacuum partners also require an unequal-time covariance and entropy calculation.

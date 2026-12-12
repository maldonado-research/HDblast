## A bound that does not require a transverse source

Let $S$ be any square-integrable symmetric trace-free stress on the unit three-sphere, supported in a cap $C$ of radius $\chi$. Let $P_B$ be the orthogonal projection onto **all** transverse, trace-free (TT) tensor harmonics with $1000\le\ell\le1048$. Norms use $\int S_{ij}^*S^{ij}\,d\Omega_3$. We ask what fraction of the original stress norm squared lies in this band.

The [coincident mode sum](../HDBLAST_TENSOR_ECHO_20261212/literature.md) at any point is
$$
\sum_{a\in B}\mathbb T_a\otimes\mathbb T_a^*
 =\frac{N_B}{5\,V} I_{\rm STF},\qquad
V=2\pi^2,\qquad N_B=\sum_{\ell=1000}^{1048}2(\ell-1)(\ell+3)=102980458.
$$
Rotations about that point act irreducibly on the five-dimensional space of trace-free symmetric tensors. The sum must be a scalar multiple of the identity, and integrating its trace fixes the constant. The factor two in $N_B$ already counts both polarizations. The extra factor $2/3$ in the directional pressure estimate does not apply to the full tensor norm.

For any unit vector $Y$ in the band, the squared pointwise norm is at most $N_B/(5V)$ by the operator norm of this evaluation map. If $P_BS\ne0$, take $Y=P_BS/\|P_BS\|$. Then
$$
\|P_BS\|^2=|\langle S,Y\rangle_C|^2
\le\|S\|^2\int_C |Y|^2\,d\Omega_3
\le \|S\|^2 \frac{N_B}{5}\frac{\chi-\sin\chi\cos\chi}{\pi}
\le \|S\|^2\frac{2N_B\chi^3}{15\pi}.
$$
At $\chi=0.00146$ the last coefficient is $0.01360198371$ rounded up. This is below **1.361%** in squared norm. The same argument bounds the fraction of a band-limited tensor's norm squared inside that cap. Neither bound assumes random phases, a particular polarization, or any alignment with the cap center.

The denominator matters. For a general stress the TT projection $P_{\rm TT}S$ can extend outside $C$. Its band coefficients are unchanged, $P_BP_{\rm TT}S=P_BS$, but its norm can be smaller. If $f=\|P_{\rm TT}S\|^2/\|S\|^2>0$, this argument gives at most $\min(1,0.01360198371/f)$ for the fraction of the TT part in the band. The stronger compact TT result requires that the TT field itself be supported in $C$ and divergence-free as a distribution across its edge. Vanishing divergence in the open cap alone does not suffice.

These are bounds on angular source coefficients. Neither the power outside this band nor the power outside the TT sector has to land at the two broad orders in the echo test. The bounds do not decide the sign of the receiver's response or the energy carried by waves. The cap radius at switch-on is conditional on the [launch assumptions](../HDBLAST_TENSOR_BAND_20261212/causality.md). A source that spreads afterward requires a time-dependent support estimate.

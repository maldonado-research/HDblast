# When does sharing a decay channel first affect visible energy?

[Study guide](README.md) · [Split energies](split.md) · [Thermal generator](cold.md) · [Coefficient checks](first.py)

**For the local equations below, the first visible energy grows quadratically in the logarithm of expansion. Sharing a channel first changes the cubic term.** This holds even with inverse reactions and the singular dependence of the coherent correction on the ratio of the energy gap to temperature. The quadratic coefficient depends on the diagonal widths. It cannot tell us whether the particles decay through common channels.

These are small-time predictions of a regulated rate model. Its single production crossing, instantaneous bath prescription and local rates are strong assumptions at such early times. The [earlier finite-time study](../HDBLAST_PLASMA_20261215/duration.md) explains why finite formation times matter. A real plasma need not obey this expansion.

## 1. Initial-value problem

Use the [split kinetic energy and energy-weighted jump](split.md) with $n=\log a$, $a_i=1$, $q_i=20$, and a finite comoving range $0\le y\le y_{\max}$ with $y_{\max}>1$. The visible energy $V$ and every heavy covariance start at zero. Use the normal occupation jump $F^+=(1-2s)F^-+sI$ with $s=1-\exp[-\beta J/(\kappa^2a^3q)]$ at $a=y$, and $J'$ from the actual weighted change. Ignore incoming anomalous pairing for this calculation.

Between jumps use the [thermal generator](cold.md) per unit $n$ with right side divided by $gq$, with instantaneous split energies $h_j=\sqrt{p^2+\mu^2r_j^2}$ and $p=\kappa y/(2a)$. In each block take
$$
 \gamma_j=\eta\mu^2r_j^2/h_j,\qquad
 X_{ij}=\sqrt{\gamma_i\gamma_j}\frac{2\sqrt{h_i h_j}}{h_i+h_j}
$$
as the input rate matrix called $\Gamma$ in the thermal construction. Compare this shared channel with independent widths $X_{ij}=\gamma_i\delta_{ij}$. Here $\eta>0$ is constant. Take $T$ in units of the oscillating field mass with [the radiation normalization](../HDBLAST_PORTAL_20261215/transport.md)
$$
 T=t_c V^{1/4}/a,\qquad
 t_c=\left(\frac{90}{106.75\pi^2}\frac{N\beta}{24\pi^2}\right)^{1/4}.
$$
This assumes immediate internal equilibration, with zero chemical potentials. A temperature inferred from total radiation energy alone cannot verify that assumption.

Let $A,L,R$ be the gain, drift and total rate of that construction and write $\mathcal W=hL+L^\dagger h$. The collision power supplied to radiation is
$$
 V'=\frac{a}{gq}\int\operatorname{tr}(\mathcal W F-hA)\,dC,
 \qquad dC=\frac{2\kappa^3y^2}{N\beta}\,dy .
$$
Free redshift changes the kinetic energy through the pressure law. Production changes the field and particles with opposite energy increments. Neither term contributes directly to $V'$. Use the [regular nonnegative solution](solution.md) conserving the stated total stress. We derive necessary asymptotics for such a solution, without assuming that the temperature is differentiable at the initial time.

## 2. Why the inverse reactions do not change the leading powers

The strictly positive masses, finite cutoff, bounded rates and Pauli bounds give $V=O(n)$ initially. Thus $T=O(n^{1/4})$. The Fermi occupation and gain are uniformly $O(\exp[-c n^{-1/4}])$ for some $c>0$. This is smaller than every positive power of $n$. The statement also holds at zero temperature by continuity. On all unswept modes (including $y<1$), variation of constants and contraction of the propagator give the same faster-than-power suppression of $F$. Incoming occupation at every early crossing is therefore negligible to all algebraic orders.

On the newly swept interval write $u=\log y\in[0,n]$. At the jump $F=s(u)I$ up to faster-than-power errors. At the initial momentum $p_*=\kappa/2$ let $R_0=X(p_*)$ and $(\mathcal W_0)_{ij}=(R_0)_{ij}\min(h_i^*,h_j^*)$, where $h_j^*=h_j(p_*)$. Both limits are uniform on the shrinking interval. The energies vary continuously, unequal masses have nonzero gap at $p_*$, and equal masses remain equal. The free commutator on the scalar initial occupation vanishes. Integrating the equation once gives uniformly
$$
 F(n,u)=s_i I+s'_i u I-\frac{s_i(n-u)}{gq_i}R_0+o(n).
$$

## 3. The two coefficients

The power trace $w=\operatorname{tr}\mathcal W=\sum_j h_j\gamma_j=\eta\mu^2\sum_j r_j^2$ is **exactly constant**, including during redshift. Put
$$
 \alpha=\frac{\operatorname{tr}(\mathcal W_0R_0)}{w}
 =\frac{\sum_{ij}\min(h_i^*,h_j^*) |(R_0)_{ij}|^2}{w}.
$$
Sum over all blocks. Define $q_\ell=q'_i/q_i=-2+J_i/(2q_i^2)$ by the initial Friedmann equation, $\tau_i=\beta J_i/(\kappa^2q_i)$, $s_i=1-e^{-\tau_i}$ and $s'_i=e^{-\tau_i}\tau_i[-\kappa^3s_i\bar w/(\beta J_i)-3-q_\ell]$. Here $\bar w=(2/N)\sum_j h_j^*$ is the mean energy weight of the initial jump. Inserting the expansion into the power integral gives
$$
 V'=\frac{2\kappa^3s_iw}{N\beta gq_i}
 \int_0^n\left[1+(1-q_\ell)n+(3+s'_i/s_i)u
 -\frac{\alpha}{gq_i}(n-u)+o(n)\right]du.
$$
It follows that
$$
 V(n)=C n^2[1+c_3 n+o(n)],\qquad
 C=\frac{\kappa^3 s_i\eta\mu^2}{\beta gq_i}\frac1N\sum_jr_j^2,\qquad
 c_3=\frac{5-2q_\ell+s'_i/s_i-\alpha/(gq_i)}{3}.
$$
Every nonzero off-diagonal rate adds a strictly positive term to $\alpha$ at fixed diagonals. The shared-channel example therefore supplies **less** visible energy than independent widths for sufficiently small positive $n$, even though the leading terms agree. This comparison is local. It does not order two whole histories.

For the [selected starting row](../HDBLAST_SEQUENCE_20261215/late.csv) at $\eta=\Delta=10^{-4}$, $C\simeq0.000663201231$. The shared and independent values of $c_3$ are about $2.631924$ and $2.666131$, respectively. Their visible energy difference in the chosen comoving normalization starts at about $-2.269\times10^{-5} n^3$. This is an analytical model comparison, not an observed energy deficit.

## 4. Implication for the cold interval

Since $C>0$, $T\sim t_c C^{1/4}\sqrt n$, with prefactor about $0.08671$ in this example. The [warm projected-rate bound](warm.md) contains $G/T$. With bounded $G$, this term has finite integral over the initial interval, of order at most $\sqrt n$. This removes a potential divergent integral at onset. The asymptotic estimate alone gives no uniform cap starting at zero. The [finite initial estimate](initial_bound.md) and [subsequent cooling bound](cooling.md) extend the argument to a finite expansion interval.

Run **python3 -I -B first.py**. It compares the grid sum and the direct trace, checks both cubic coefficients and integrates a separate constant-coefficient cold example using matrix exponentials and quadrature over the ages of newly injected cells. On reducing the logarithmic time from $10^{-2}$ to $10^{-5}$ the relative error in the frozen estimate of $C$ falls from about $3.5\times10^{-4}$ to $3.5\times10^{-7}$. That check isolates the leading normalization. It does not solve the full time-dependent cosmological system.

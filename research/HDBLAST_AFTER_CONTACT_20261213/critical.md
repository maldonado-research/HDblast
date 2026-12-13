# Approaching the singular radius from below

**For the original free magnetic seed, the acceleration has no pointwise limit at any fixed positive time as $K$ increases to $K_*$ from below.** In this one-sided limit the electric and magnetic wave coefficients themselves converge uniformly on compact time intervals. A single oscillatory spectral component retains a tiny but strictly positive weight while its frequency tends to infinity.

Use [the linear electric model](electric.md) with $f=0$, $x_0\ne0$, $Z_K=a\log K$ and $K_*=\exp(1/a)$. The second graph term starts at $R=10^6$. Put
$$
 Q_L=c^2+\int_0^L W(r)\Omega_r^2\,dr,\qquad \delta=Q_R/Q_{K_*}.
$$
These are moments of a finite spectral band, with $0<\delta<1$. For $K<K_*$ the [isolated upper pole](spectral.md) is at $z_K=-\nu_h^2<-\Omega_K^2$. For $K>K_*$ take $z_K=\sigma_K^2>0$. The zero equation gives
$$
 (Z_K-1)z_K=c^2+\int_0^K\frac{W\Omega_r^2}{1+\Omega_r^2/z_K}\,dr .
$$
As $K\to K_*$ from below, the right side is at least $Q_K$, so $|z_K|\to\infty$. From above the same divergence follows from [the rate estimate](electric.md). Consequently $(Z_K-1)z_K\to Q_{K_*}$ from either side since all radii in a neighborhood of $K_*$ are bounded.

In the [time-domain representation](continuum.md), the coefficient of this cosine or hyperbolic cosine is
$$
 m_K=-\frac{H_R(z_K)}{z_KD'_K(z_K)}
     =\frac{c^2+\int_0^R W\Omega_r^2/(1+\Omega_r^2/z_K)\,dr}
            {c^2+\int_0^K W\Omega_r^2/(1+\Omega_r^2/z_K)^2\,dr}
 \longrightarrow\delta.
$$
The supercritical residue bounds give $5.64\times10^{-549}\le\delta\le5.68\times10^{-549}$.

After removing this one component, the remaining positive measures on squared frequency have support in $[0,\Omega_{2K_*}^2]$ for $K$ sufficiently close to $K_*$. Their transforms converge at each fixed $z>0$ to $T_{K_*}(z)$ since $D_{K_*}(z)>0$ and $m_K z/(z-z_K)\to0$. By the compactness and uniqueness argument of [the time-domain calculation](continuum.md), the remaining cosine sums or integrals converge uniformly on compact time intervals to a continuous function $F$ with $F(0)=1-\delta$.

For any fixed $\eta>0$, continuity of the upper frequency in $K$ and its divergence yield sequences approaching $K_*$ from below with $\cos(\nu_h\eta)=+1$ and $-1$. The two limiting values of $d_K(\eta)/d_{0,K}$ along these sequences are $F(\eta)\pm\delta$. The oscillatory component contributes at most $m_K/\nu_h$ to the first integral of the normalized acceleration and $2m_K/\nu_h^2$ to the second. Both vanish, and $d_{0,K}$ has a finite nonzero limit. This explains why convergence of $y$ and $x$ alone could miss the singularity. The result concerns a formal critical radius enormously larger than the finite shell range.

# A check against vacuum polarization and the cost of moving the cutoff

**The frequency-dependent part of the linear electric response agrees with the standard spinor vacuum polarization after matching the sign convention.** The cutoff error is small at fixed positive Laplace frequency. Probing progressively faster changes as the momentum range grows gives a different limit. This distinction matters when interpreting a pole far above the physical scales tested.

## 1. An independent normalization

Use the [electric calculation](electric.md) with $z=s^2>0$, mass $\mu$, $\kappa=q^2/(2\pi^2)$ and $a=\kappa/3$. Write $t=4(r^2+\mu^2)$ for squared pair frequency, $t_0=4\mu^2$, $U_K=4(K^2+\mu^2)$, $\beta(t)=\sqrt{1-t_0/t}$ and $V(t)=\beta(t)(1+2\mu^2/t)$. Changing variables in the radial integral gives
$$
 B_K(z)=\frac a2\int_{t_0}^{U_K}\frac{V(t)}{t+z}\,dt,\qquad
 \Delta_K(z)=B_K(z)-B_K(0)=-\frac{az}{2}\int_{t_0}^{U_K}\frac{V(t)}{t(t+z)}\,dt .
$$
This difference removes the logarithmic local term. It tests the response to the history, independently of the initial-state numerator.

[Aleksandrov et al., equations 115–116](https://arxiv.org/html/2602.00873#S5.E115) give $\operatorname{Im}\Pi_R(t)=-q^2 V(t)/(12\pi)$ above threshold in their conventions. Inserting $k^2=-z$ in their subtracted dispersion relation gives $\Delta_\infty(z)=-\Pi_R(-z)$. For $s=0^+-i\nu$ with $\nu>2\mu$, this predicts a **positive** imaginary part $q^2V(\nu^2)/(12\pi)$ on the retarded edge of our kernel. The comparison concerns a single linear insertion on a constant-mass background. Inverting the coupled response requires an additional stability analysis.

A second formula on the positive real axis is
$$
 \Delta_\infty(z)=-\kappa\int_0^1 x(1-x)
     \log\!\left(1+\frac{z}{\mu^2}x(1-x)\right)\,dx .
$$
Indeed, after folding about $x=1/2$ put $b=|2x-1|$. Integrate $(1-b^2)\log[1+z(1-b^2)/(4\mu^2)]$ by parts with primitive $b-b^3/3$ for the polynomial factor. Both boundary terms vanish. The result is exactly the dispersion integral with $b=\beta(t)$. The slope at zero is $-\kappa/(30\mu^2)$.

## 2. Fixed and moving frequencies

Put $\delta_K=\Delta_K-\Delta_\infty$. Replacing $V$ by one in the omitted integral over $t\ge U_K$ gives
$$
 0<\delta_K(z)<\frac a2\log(1+z/U_K)<\frac{\kappa z}{24K^2}.
$$
There is also a uniform estimate over all positive $z$. With $u=t_0/t$ one has $0\le1-V\le1-V^2=(3u^2+u^3)/4\le u^2$. Bounding $z/(z+t)$ by one yields
$$
 0<\frac a2\log(1+z/U_K)-\delta_K(z)
 \le\frac a4(t_0/U_K)^2.
$$
At $K\ge10^6$ the right side is below $6\times10^{-30}$. For $z=\rho U_K$ at fixed $\rho>0$, the omitted part thus tends to $(a/2)\log(1+\rho)$. At $\rho=1$ it exceeds 0.000537 in the limit. The number refers to a dimensionless response coefficient.

## 3. The sign of the mass correction to the electric root

Let $K_*=\exp(1/a)$ and take **any finite** $K>K_*$. In the frozen linear model the squared growth rate $z_K$ solves
$$
 D_K(z)=1-a\log K+B_K(z)+c^2/z=0 .
$$
Here $|c|<5.65\times10^{-9}$ and $.28<\mu<.287$. The following refinement of the [rate bound](electric.md) includes the region arbitrarily close to the critical cutoff from above. Put $A=K_*^2/K^2$ and $z_K=\sigma_K^2$. Then
$$
 (1-A)z_K-4K_*^2=(4A-6)\mu^2+\frac{2c^2}{a}+\epsilon_K,
 \qquad |\epsilon_K|<9\times10^{-559}.
$$
In particular, the shift on the left is **negative**, between $-.495$ and $-.156$. This error controls an approximation to the root of a specified operator for exact parameters. Any uncertainty in the input data, especially $q$, must be treated separately. The finite cutoffs of the [shell study](https://doi.org/10.5281/zenodo.25142899) are vastly smaller than $K_*$. The supercritical result tests a formal extrapolation.

For the proof extend $V$ by zero below $t_0$ and write
$$
 R(z)=\frac a2\log(1+U_K/z)-B_K(z)
     =\frac a2\int_0^{U_K}\frac{1-V(t)}{z+t}\,dt .
$$
The primitive of $V$ above threshold is $t\beta^3$. Thus $\int_0^\infty(1-V)\,dt=6\mu^2$. The missing tail beyond $U_K$ costs at most $t_0^2/U_K$. In the retained part bound $(1-V)t/(z+t)$ by $t/z$ below threshold and by $t_0^2/[t(z+t)]$ above. This gives
$$
 0<6\mu^2-\frac{2zR(z)}a\le
 \frac{t_0^2}{U_K}+\frac{t_0^2}{z}\left[\frac12+\log(1+z/t_0)\right].
$$
Write $D_K=(a/2)\log(A+A U_K/z)-R+c^2/z$. The [electric root](electric.md) satisfies $z_K>K_*^2$. Since $R(z)\ge(a/2)\log(1+t_0/z)$, at the root $R(z_K)>a\mu^2/z_K>c^2/z_K$. Thus for $X=A+A U_K/z_K$,
$$
 0<\log X=\frac2a[R(z_K)-c^2/z_K]<6\mu^2/z_K<1/2.
$$
Consequently $0<X-1-\log X<(\log X)^2$. Substitute into $z_K(X-1)=4K_*^2+4A\mu^2-(1-A)z_K$ to get the stated formula. The combined error is at most
$$
 \frac{t_0^2}{U_K}+
 \frac{t_0^2}{z_K}\left[\frac12+\log(1+z_K/t_0)\right]
 +\frac{(6\mu^2)^2}{z_K}.
$$
Here $\log(1+z/t_0)/z$ decreases and $\log(1+K_*^2/t_0)<1300$. The result passes to the limiting root with $A=0$ by continuity.

[The checker](related.py) uses the rational margins in [electric.py](electric.py) and compares the radial, spectral-tail and Feynman-parameter integrals at six positive arguments using mpmath with 68 decimal digits. Numerical agreement at these test points is independent of the analytic proof.

## 4. Precedents and scope

* [Rogers, Phys. Rev. D 42, 2069 (1990)](https://doi.org/10.1103/PhysRevD.42.2069) studied a homogeneous semiclassical field coupled to a **scalar** vacuum. The published abstract reports an exponentially growing Landau ghost in the linear Laplace solution and a restriction on initial data suppressing it. [Low](https://arxiv.org/abs/hep-th/9702151) discusses the conditional runaway associated with an anomalous pole in spinor QED. These precedents caution against identifying an ultraviolet pole with a cosmological signal.
* With $e^{-i\nu t}$ in the inversion, an unstable retarded solution needs a contour above growing poles. See [Carrington and Rebhan, equation 34 and figure 4](https://arxiv.org/html/0906.5220#S6.F4) for an explicit example in a different plasma. Integrating just on the real axis can miss the growing term. The [earlier scalar elimination](https://github.com/maldonado-research/faster-than-light/blob/65c0e6b0ac60f20e43e3992584d73d27d77b13c3/docs/COUPLED_SCALAR_RESPONSE.md#L57-L77) provides a check on retaining the retarded convolution when eliminating one field. The present local calculation does not measure a spatial propagation speed.
* The [three-variable relaxation example](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/cc46c81000db55e21b652f124db2659a605b6de1/checkpoint_2026_12_12/compression/RESPONSE.md#L64-L68) reproduces a static response while changing the large-frequency limit. The [earlier HDblast bath study](https://doi.org/10.5281/zenodo.24361277) found differing histories despite static matching. That is why the check above compares a whole frequency-dependent difference. A separate [four-dimensional continuum construction](https://doi.org/10.5281/zenodo.23244754) reproduces selected higher-dimensional response functions. Kernel agreement alone provides no unique identification of an extra dimension.

On 13 December 2026, before this study, the Zenodo [creator query](https://zenodo.org/api/records?q=metadata.creators.person_or_org.name%3A%22Maldonado%2C%20Ricardo%22&all_versions=true&size=25&sort=mostrecent) returned 161 distinct versions. The [ORCID query](https://zenodo.org/api/records?q=metadata.creators.person_or_org.identifiers.identifier%3A%220009-0009-3937-6527%22&all_versions=true&size=25&sort=mostrecent) matched 151, all present in that set. Both gave the same nine latest records. The only new record since the [preceding inventory](https://github.com/maldonado-research/HDblast/blob/13b8ab61d6a724b83ce55469f7a7e40894b6e646/research/HDBLAST_PAIR_SOURCE_20261213/related.md) was [the pair study](https://doi.org/10.5281/zenodo.25142899). We compared public metadata and screened the six related GitHub project overviews. The selected methodological comparisons above come from projects sharing an author.

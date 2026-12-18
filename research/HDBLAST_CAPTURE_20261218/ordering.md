# More energy can enter while less remains bound

[Study guide](README.md) · [Contact formulas](scattering.md) · [Measurement bounds](resolution.md)

In the tuned recoil model, increasing the donor mismatch strictly increases both the probability of any excitation and the mean energy lost by the source. This holds throughout the specified range, even though a nonzero mismatch removes the strongly coupled threshold level. The conclusion applies to one-sided incidence, $\lambda=2$, $q=g^2/a=d$, $0\le h\le0.0025$ and incident energy in $[2.24,2.26]$.

## An ordering of the full spectrum

Consider two half-splittings $0\le h_1<h_2$. Write $\nu_h$ for the spectral probability measure in the odd donor, and $\nu_0^+$ for the even donor at matching. The odd state has the same mean internal energy $d$ for every splitting. Its spectral law increases in **convex order**. For every twice continuously differentiable test function $f$,
$$
 \int f\,d(\nu_{h_2}-\nu_{h_1})
 =(h_2^2-h_1^2)\iiint f[x,y,z]\,
 d\nu_{h_1}(x)d\nu_0^+(y)d\nu_{h_2}(z).
$$
The second divided difference in the [measurement proof](resolution.md) averages $f''$ over a triangle of area $1/2$. This gives the sign for convex $f$ and a strict inequality when $f''>0$. Approximate a general continuous convex function uniformly by smooth convex ones, for example with Bernstein polynomials on the common spectral interval.

For the proof write $r_h(\zeta)$ for the odd element of $(\zeta-H_h)^{-1}$, and $r_0^+$ for the even element at matching. Eliminate the even channel using the rank-one mixing between the parity sectors. For nonreal $\zeta$,
$$
 r_h=\frac{r_0}{1-h^2r_0 r_0^+},\qquad
 r_{h_2}-r_{h_1}=(h_2^2-h_1^2)r_{h_1}r_0^+r_{h_2}.
$$
The product on the right integrates the divided difference of $f(v)=(\zeta-v)^{-1}$. Expanding at infinity proves the identity for polynomials. Uniform approximation of the second derivative followed by two integrations proves the stated version.

## From spectral spread to energy transfer

At every incident energy, $L=\int (E-1-e)^{-1/2}d\nu_h(e)$ strictly increases, while $Y=\int (E-1-e)^{1/2}d\nu_h(e)$ strictly decreases. These functions of $e$ are strictly convex and strictly concave respectively. The bound $x=L/\sqrt E<0.669$ from [the rational estimates](resolution.md) keeps the experiment on the increasing part of $P=2x/(1+x)^2$. The conditional mean deposit $E-Y/L$ is positive and increasing. Hence both $P$ and the mean deposit $P(E-Y/L)$ strictly increase. Averaging either quantity over the same incident packet preserves its strict order. The ratio of two separately averaged quantities would require a further argument.

By contrast, at exact matching there is a normalizable odd state of weight $1/A$ at the bottom of the band. At every positive $h$ only the deeper level is bound and its odd mass is $O(h^2)$ as $h\downarrow0$. All recoil factors stay bounded and positive on the incident interval. Therefore the bound probability and bound energy fall discontinuously from a positive value at matching to a right limit of zero. The freely separating probability has the complementary jump. This is a statement about the infinite-time channel decomposition. The [finite-time calculation](clocks.md) proves continuity instead at each fixed observation time.

For the specified uniform packet and $h=0.00125$ the changes from matching are approximately $+5.43\times10^{-8}$ in total excitation probability and $+4.24\times10^{-7}$ in mean energy transferred. The [interval table](capture.csv) resolves the signs. The bound probability falls by about 0.3150. This comparison gives a counterexample within the model to inferring the direction of change in storage from the direction of change in energy transfer.

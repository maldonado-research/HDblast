# Which parts of the current escape the two retained waves?

**A pure harmonic 12 can drive harmonic 14 almost as strongly as itself.** Suppose the local electric field maintains the short wave's spatial profile and one sign, with peak magnitude at most $0.046 E_0$. In the fresh, collisionless local model below, whenever the current is nonzero,

$$
 \frac{\|J_{+14}\|_2}{\|J_{+12}\|_2}>0.7443,\qquad
 \frac{\|J_{+12}\|_2^2}{\|J\|_2^2}<0.4386,\qquad
 \frac{\|J_{\rm grad}\|_2^2}{\|J\|_2^2}>0.0802 .
$$

The subscripts denote orthogonal projections onto curl eigenspaces and gradients. The projection onto harmonic 3 vanishes by parity. These are statements about the current in an imposed profile. A projected solver can balance work exactly while omitting most of the squared current norm. These percentages neither measure energy transfer nor predict a mixed solution. The field cap is a hypothesis here.

## Exact decomposition on the unit three-sphere

Use the [spherical profiles and orientation](https://github.com/maldonado-research/HDblast/blob/5e2f8630bd461d0a4b8b9d49819288fdff3fe8fc/research/HDBLAST_TWO_WAVES_20261213/spatial.md). Let $t=|z_1|^2$ be a spatial coordinate, $\eta=\operatorname{Im}\sum\bar z_i dz_i$, $\theta=z_1 dz_2-z_2 dz_1$ and $V=\sqrt{11}\operatorname{Re}(z_1^{10}\theta)$. We use normalized volume, so $t$ is uniform on $[0,1]$ and the two phases $\phi_i=\arg z_i$ are independent and uniform. Then $|V|=p=\sqrt{11}\,t^5$, $\|V\|_2=1$ and $C V=12V$ for $C=*d$ on one-forms. Interchanging the two complex coordinates gives the same squared projections.

For a current $J=g(t)V$ expand
$$
 L_k=\sqrt{\frac{2k+11}{11}}P_k^{(0,10)}(2t-1),\qquad
 U_k=L_k V,\qquad c_k=\int_0^1 11t^{10}L_k g\,dt .
$$
The Jacobi polynomials $L_k$ are orthonormal for the probability weight $11t^{10}dt$. Thus $J=\sum c_k U_k$ and $\|J\|_2^2=\sum c_k^2$. Write $\ell=10+2k$. **Each $c_k^2$ splits exactly** among the following orthogonal components.

| Curl eigenvalue | Fraction of $c_k^2$ |
|---|---:|
| $+(\ell+2)$ | $(k+11)(k+12)/[(\ell+1)(\ell+2)]$ |
| Zero, a gradient | $2k(k+11)/[\ell(\ell+2)]$ |
| $-\ell$ | $k(k-1)/[\ell(\ell+1)]$ |

To see this, use the orthonormal coframe $(\eta,\operatorname{Re}\theta,\operatorname{Im}\theta)$. Its exterior derivatives are twice the cyclic wedge products, so the dual fields $X_i$ satisfy $[X_i,X_j]=-2\varepsilon_{ijh}X_h$. Each is Killing. For scalar coefficient functions write $\Delta=\sum_i X_i^2$. In this frame $C u=2u+T u$, with $(T u)_i=\varepsilon_{ijh}X_j u_h$. Contracting the alternating tensors and commuting the derivatives gives

$$
 C^2 u=2C u-\Delta u+\nabla\operatorname{div}u .
$$

Here $\Delta$ acts on the three coefficients separately and commutes with the $X_i$. In the coordinates above,
$$
 \Delta(z_1^{10} L_k)=z_1^{10}\left[4t(1-t)L_k''+4(11-12t)L_k'-120 L_k\right]
 =-\ell(\ell+2)z_1^{10} L_k .
$$
The second equality follows from the Jacobi equation. Distinct $k$ therefore stay orthogonal after the projections. For each $U_k$, the gradient component is $-\nabla\operatorname{div}U_k/[\ell(\ell+2)]$. Its squared norm is $\|\operatorname{div}U_k\|_2^2/[\ell(\ell+2)]$. The phase average of $(V\cdot\nabla t)^2$ equals $2t(1-t)p^2$. Integration by parts in the Jacobi equation gives
$$
 \|\operatorname{div}U_k\|_2^2=2\int_0^1 11t^{10} t(1-t)(L_k')^2 dt=2k(k+11).
$$
On the divergence-free remainder, $C$ is self-adjoint and its quadratic equation has roots $\ell+2$ and $-\ell$. Their fractions follow from unit norm and $\langle U_k,CU_k\rangle=12$, since $*(dL_k\wedge V)$ is pointwise perpendicular to $V$.

### Explicit first omitted fields

Set $L=L_1=\sqrt{13/11}(12t-11)$, $e=V/p$, $b=2p\sqrt{t(1-t)}\sin(11\phi_1+\phi_2)$. Since $dt=-2\operatorname{Re}(\bar z_1\bar z_2\theta)$, one has $*(dt\wedge V)=b\eta$. The table at $k=1$ leaves just two components. Their unit profiles are
$$
 Z_{14}=\frac{12L p\, e+L'b\,\eta}{\sqrt{168}},\qquad
 G=\frac{\sqrt7}{14}\left(2L p\,e-L' b\,\eta\right).
$$
Indeed $Z_{14}=C U_1/\sqrt{168}$ and $U_1=\sqrt{6/7}Z_{14}+G/\sqrt7$. The products $p e$ extend through $p=0$. Adding $Z_{14}$ makes even the field magnitude generally depend on an angle. A radial quadrature alone would miss this. A nonzero gradient current requires a longitudinal electric response and charge continuity, or compensating currents, in a full electromagnetic evolution.

## A bound over a whole interval of one sign

Assume no initial charges, a homogeneous radius, fixed-axis local acceleration, zero transport, no deflection, no collisions and the fresh source of the [two-wave study](https://doi.org/10.5281/zenodo.25140746). Reverse the common sign if needed. At every birth time let the physical local field in units of $E_0$ have magnitude $v w$ with $w=t^5$ and $v\le .046$. Set $A=\pi\mu^2/v$ for nonzero $v$. With $\mu=.28611890789888017$, $A>5.5$. The instantaneous weight for both charges is proportional to $w^2 e^{-A/w}$. The current divided by $p$ thus has two types of nonnegative contributions, up to spatially constant factors,

$$
 g_b=e^{-A/w}\sqrt{m_b^2+d w},\qquad
 g_c=\frac{w^2 e^{-A/w}}{\sqrt{m^2+d w+H^2 w^2}} .
$$

For the birth cost divide the local creation power by field magnitude. For conduction the impulse since birth is $H w$ with $H\ge0$. Here $m_b,m$ denote the scaled positive masses at birth and observation, and $d w$ is the transverse squared momentum for a given transverse label. All time and label weights, including the factor $H$ in the conduction numerator, are nonnegative and independent of $t$.

Both contributions divided by $F(t)=e^{-5.5/w}$ are nondecreasing in $t$, hence so is their superposition $g/F$. With respect to the probability density proportional to $11t^{10}F$, the normalized ratio $h=(g/F)\langle F\rangle/\langle g\rangle$ has mean one. Here $\langle\cdot\rangle$ alone uses the weight $11t^{10}$. Nonnegative covariance of increasing functions first gives
$$
 \frac{c_1(g)}{c_0(g)}\ge\frac{c_1(F)}{c_0(F)}
$$
by pairing $h$ and $L_1$. Pairing $h^2$ and $F$ under the same tilted probability and using Jensen gives
$$
 \frac{\langle g^2\rangle}{\langle g\rangle^2}\ge
 \frac{\langle F^2\rangle}{\langle F\rangle^2}.
$$
Only $k=0$ contributes to $+12$ and only $k=1$ to $+14$. All $k\ge1$ put at least $1/7$ of their squared norm into gradients. Applying the table with the checked reference values below proves the opening bounds.

These same local laws also force **opposite helicity**. The exponential is strictly increasing and strictly convex as a function of $t$ for $A>6/5$. The birth square root is nondecreasing and convex. For the conduction prefactor $f=w^2/\sqrt{m^2+dw+H^2w^2}$, let $D=w\partial_w$ and $u=D\log f$. Then $u=2-\mathbb E(j)/2\ge1$ and $Du=-\operatorname{Var}(j)/2\ge-1/2$ for $j=0,1,2$ with weights proportional to $m^2,dw,H^2w^2$. Therefore $t^2 f''/f=5u(5u-1)+25Du>0$. The nonzero current profile $g$ is strictly convex. Integrating the Rodrigues formula twice gives $c_2>0$, since $t^{10}P_2^{(0,10)}(2t-1)=\tfrac12\partial_t^2[t^{12}(1-t)^2]$. This term drives both $+16$ and $-14$.

## Quantitative checks

For a fixed profile with $A=5.75$ the peak is $.044728 E_0$ to six decimals. At switch-on, integrating the transverse label gives the birth shape $B$. The large-time slope of conduction current in a continuously maintained profile has shape $S$ from unit limiting speed. With $x=A/w$ these are
$$
 B=e^{-x}\int_0^\infty e^{-z}\sqrt{1+z/x}\,dz,
 \qquad S=w e^{-x}.
$$

| Shape | Retained $+12$ | Higher positive | Gradient | Negative | Amplitude $+14/+12$ |
|---|---:|---:|---:|---:|---:|
| Reference $F$ | .438584 | .442075 | .114422 | .004919 | .744376 |
| Birth $B$ | .425462 | .450466 | .118725 | .005347 | .753150 |
| Sustained slope $S$ | .394037 | .469762 | .129663 | .006538 | .773456 |

The first four columns are fractions of the squared norm. The final column is a norm ratio. Run `python -I -B closure.py` for the [rational checker](closure.py). It verifies every entry within $10^{-6}$, leaving less than $10^{-8}$ of the squared norm in $k>20$. The static checks are separate from the time-dependent bound.

For reproducibility the checker integrates the unnormalized polynomial moments and the squared norm. Below $t=1/2$ it uses $e^{-x}<2^{-176}$. On the other half it uses 64 equal panels and 28 equally spaced midpoint nodes per panel. Exact cardinal weights reproduce powers through degree 27. On a complex disk of radius $1/8$ at each panel center one has $|t|\le9/8$ and $|\arg t|\le\arcsin(1/4)<\pi/10$. Hence $\operatorname{Re}x>0$. The birth integral is analytic there and bounded by $\sqrt{1+|1/x|}<2$ by Jensen. All shapes have modulus below 2. The Jacobi binomial expansion gives $|P_k^{(0,10)}(2t-1)|\le(9/8)^k{2k+10\choose k}$. For each weighted integrand the Cauchy bound on the Taylor tail is the resulting modulus bound times $(1/32)^{28}/(1-1/32)$. Integrating and applying the signed quadrature adds a factor equal to the interval length times one plus the sum of absolute normalized weights.

At rational nodes the checker bounds $e^{-x}$ by $(1-x/L)^L$ and $(1+x/L)^{-L}$ with $L=2^{150}$. For $I_j=\int_0^\infty u^j e^{-x(2u+u^2)}du$ a substitution and integration by parts give $B=e^{-x}(1+I_0)$. Put $r_j=I_j/I_{j-1}$ for $j\ge1$. Then $r_j=j/[2x(1+r_{j+1})]$ and $I_0=1/[2x(1+r_1)]$. Start with $0\le r_{256}\le256/(2x)$ and round outwards at spacing $2^{-320}$. Parseval bounds the uncomputed remainder by one minus the sum of the lower squared fractions.

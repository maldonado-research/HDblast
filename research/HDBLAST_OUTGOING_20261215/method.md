# Matching to an infinite chain by contour integration

[Overview](README.md) · [Program](contour.py) · [Independent test](absorber.md) · [Underlying Hamiltonian](../HDBLAST_SLAB_20261215/source.md)

## Isolate the endpoint

Use the real orthonormal basis of the [reference calculation](../HDBLAST_BAND_20261215/curves.py). Suppress tensor identities and let $\chi$ restrict the interaction to $0\le x\le L$. The conditional channel after the spin transformation is $h=H_+-E_g$. Let $C$ convert donors and $S$ redirect the two fermions. The identity $R=2|0\rangle\langle0|-I$ makes the full Hamiltonian

$$
\mathcal H=h+D_x+|0\rangle\langle0|\,2\chi C,\qquad
D_x=-\partial_x^2/(4K)-\delta N+\chi(-C+\ell S).
$$

The chain index zero is special. At all other indices the operator separates into a spatial problem and a uniform chain. For $z$ above the real axis use the spatial Green operator $G_x(z)=(D_x-z)^{-1}$ restricted on both ends to the interaction interval. Its boundary value from above uses outgoing waves. In the notation of the [endpoint spectral measure](../HDBLAST_BAND_20261215/bath.md), let $w=63/64$ be the mass of the ground pole and set

$$
\lambda(k)=65/8+2\cos k,\quad
G_c(E)=\int_0^\pi G_x(E-\lambda(k)+i0)
\frac{2\sin^2 k}{\pi(65+16\cos k)}\,dk,\qquad
G=wG_x(E+i0)+G_c(E).
$$

For a unit incoming plane wave in the ground channel, write $u_{\rm ref}$ for its spatial solution with $D_x$ alone. Restrict the full solution to chain site zero on the slab, calling it $f$. The resolvent equation with this sign convention gives

$$
(I+G\,2C)f=\sqrt w\,u_{\rm ref},\qquad
j=2Cf,\qquad u_g=u_{\rm ref}-\sqrt w\,G_x(E+i0)j .
$$

Only the ground component $u_g$ has open channels in the exterior at energy 5. At the left endpoint subtract the incident vector from $u_g(0)$ to get the reflected amplitudes. At the right use $u_g(L)$ for transmission. Multiply squared amplitudes by the velocity ratio $\sqrt{1+\delta n/E}$ for occupation $n$.

## Spatial calculation and the contour

Expand the field on the slab in orthonormal shifted Legendre polynomials $\phi_r(x)=\sqrt{(2r+1)/L}\,P_r(2x/L-1)$. The derivative inner product vanishes for opposite parities. Otherwise it is $2\sqrt{(2r+1)(2s+1)}\,m(m+1)/L^2$ with $m=\min(r,s)$. The weak form of $D_x-z$ includes the outgoing boundary term at each end $b$,

$$
-i\sqrt{(z+\delta n)/(4K)}\,\phi_r(b)\phi_s(b).
$$

The square root is positive in open channels and positive imaginary in closed ones. The incident source adds $-2ik_{\rm in}\phi_r(0)/(4K)$ on the unconverted channel to the right side, $k_{\rm in}=\sqrt{4KE}$. Inverting the resulting matrix gives the restricted Green function used above.

The real integral for $G_c$ encounters poles where $D_x$ has localized states. Evaluating at real quadrature nodes alone would lose their outgoing contribution. Use $k=u+i\alpha\sin u$ on $0\le u\le\pi$, including its Jacobian. Inside the deformation $\operatorname{Im}(E-\lambda(k))>0$, so all spatial resolvents use the physical upper half-plane. The measure has no poles in the region for the reported $\alpha<1$. Deform first at positive imaginary part of $E$ and then approach the real energy. The numerical calculation checks that neither endpoint is a spatial pole in the finite basis. The integral of the deformed measure gives $1-w$ to within $10^{-11}$. The runs use (basis size, Gauss order, height) equal to $(80,64,0.60)$, $(90,80,0.85)$ and $(98,96,0.48)$. These choices change several errors at once. A separate boundary method tests the result.

## Flux from the localized spatial modes

The incident current is $k_{\rm in}/(2K)$. The flux emitted by the induced continuum source is $2\,\operatorname{Im}\langle j,G_c j\rangle$, from integrating the probability continuity equation for a driven outgoing field. Thus the expected internal fraction is

$$
1-\mathcal R-\mathcal T=
\frac{4K}{k_{\rm in}}\operatorname{Im}\langle j,G_c j\rangle .
$$

At $E=5$ the whole integration range of spatial energies is below the exterior threshold $-1/4$. Only poles of $G_x$ can contribute to the imaginary part. Using $\operatorname{Im}(\beta-z-i0)^{-1}=\pi\delta(\beta-z)$ here for a real energy argument $z$, the fraction can be evaluated on the real axis as

$$
\frac{4K}{k_{\rm in}}
\sum_{\beta}
 \frac{\sin k_\beta}{65+16\cos k_\beta}
 \left|\langle y_\beta,j\rangle\right|^2,\qquad
\cos k_\beta=\frac{E-\beta-65/8}{2}.
$$

Include the normalized spatial eigenstates $y_\beta$ with $-41/8<\beta<-9/8$ and $0<k_\beta<\pi$. The two endpoints here are $5-81/8$ and $5-49/8$. The positive weight uses the magnitude of the group velocity. There is no doubling for positive and negative wave numbers because this is a half-line endpoint measure.

To locate the poles, split the real spatial form into even and odd parity. As $\beta$ increases, the form decreases strictly from the $-\beta I$ term and the decreasing real boundary impedances. Each ordered eigenvalue crosses at most once. Bracket each crossing by the two endpoints. A null vector of unit norm on the slab has extra squared norm outside it,

$$
\sum_{b=0,L}\sum_n
\frac{|y_{\beta,n}(b)|^2}{2\sqrt{4K(-\delta n-\beta)}} .
$$

Add this term before normalizing the pole residue. It is the integral of the exterior exponential tails. In the 98-function calculation the residue sum differed from the spatial deficit by less than $2\times10^{-11}$ in all four cases. The sum uses a fresh eigenvalue calculation but the same induced current $j$. An independent absorbing boundary test is therefore important.

# Several directions in one gravitational field

[Study](README.md) · [Symbolic checks](flow.py) · [Earlier null coordinates](../HDBLAST_OBLIQUE_TRANSPORT_20261226/geometry.md) · [Polar comparison](../HDBLAST_OBLIQUE_TRANSPORT_20261226/polar.md)

Overlapping beams exchange Kodama energy through the common geometry. The exchange cancels in the total, so energy conservation alone can miss an error in individual ray energies. A second check follows from the **spread of impact parameters**.

## Local equations

Use $G_{ab}-6g_{ab}=6T_{ab}$ and write
$$
 x=1/e-1/r,\quad f=1+r^2-\mu/r^2,\quad F=f/r^2,\qquad
 d\sigma^2=-f(dT-\chi\,dx)^2-2r^2(dT-\chi\,dx)dx+r^2d\Omega_3^2 .
$$
In the outgoing chart $A\,du=dT-\chi\,dx$, choose $T_u=A>0$ and $\chi=T_x|_u$. Set $T=0$ on the first radial null surface from launch wherever that surface is inside the annulus. The static proper clock at fixed $r$ advances by $\sqrt f\,dT$. We assume $f>0$, collisionless outward particles, isotropic tangent orientations and no other bulk matter. A sum can denote integration over a continuum of directions.

For each branch $i$ normalize the emitted particle energy to one. Let $K_i=\sqrt f\,E_i$ be its Kodama energy using the local static energy $E_i$, and $\ell_i$ its conserved angular momentum magnitude. Define
$$
 p_i=\ell_i/K_i,\quad L_i=p_i^2,\quad c_i=\sqrt{1-F L_i}>0,\quad
 d_i=(1-c_i)^2/c_i .
$$
Here $p_i$ denotes the impact parameter, distinct from the canonical momentum in the earlier Hamiltonian formulation. At emission $T_s=1/b$, $K_i=b=\sqrt{f(e)}$, $\ell_i=e\sqrt{1-C_i^2}$ for proper time $s$ and emission cosine $C_i$. If $J_{e,i}$ is emitted power per area, packet counting on the sphere gives
$$
 M_i=4 e^3 J_{e,i} K_i\,\frac{\partial s_i}{\partial T}
     =4 r^3 f \rho_i c_i,\qquad M=\sum_i M_i .
$$
Indeed the energy crossing a fixed sphere per unit solid angle is $e^3 J_{e,i}\,ds_i$ times $K_i/\sqrt f$. Divide by $r^3\sqrt f\,dT$ to get $\rho_i c_i$. This formula assumes an increasing arrival map in each branch. A fold requires a sum over preimages with absolute Jacobians and separate regularity analysis. The normalization extends to a spectrum with the same directions by linearity in the emitted energy weights.

The static Einstein projections give
$$
 \mu_T=-M,\qquad \chi_T=\frac{\sum_i M_i d_i}{2f^2},\qquad
 \mu_x|_u=4r^5\sum_i\rho_i(1-c_i).
$$
Thus one can integrate the first two along $T$ starting with $\mu=8,\chi=0$ at the radial front. A ray has $k_T=-K_i$ and $k^x=K_i c_i/r^2$. The null direction and the covariant geodesic equation $dk_T/d\lambda=(\partial_T g_{ab})k^ak^b/2$ imply
$$
 \frac{dT_i}{dx}=V_i=\chi+\frac{L_i}{c_i(1+c_i)},\qquad
 \frac{d\log K_i}{dx}=G_i=\frac{M d_i}{2f^2}-\chi_T
 =\sum_j\frac{M_j(d_i-d_j)}{2f^2}.
$$
These coefficients include the radial limit $c_i=1$. In particular a radial ray can lose Kodama energy in a mixed field. Independently the polar-frame rates are $d\mu/dx|_i=4r^5(\rho-J/c_i)$ and $G_i=2r^3[(c_i+1/c_i)J-\rho-P]/f$, where $(\rho,J,P)=\sum_i\rho_i(1,c_i,c_i^2)$.

Because $M_i\,dT/K_i$ transports a fixed emitted weight, $\partial_x M_i+\partial_T(V_iM_i)=G_iM_i$. Pairwise antisymmetry gives $\sum M_iG_i=0$. Summing and integrating from the front gives $\mu_x|_T=\sum_i M_i V_i$ since the first front has no flux across it. Adding $\chi\mu_T$ recovers exactly the third Einstein projection. This verifies local compatibility. It does not prove global regularity.

## Absorbing boundary

At the wall $a=r$, $Y=a^4R$, $S=9/8+R$ and $H=\sqrt{S^2-F}>0$. Its proper time satisfies $dt/dx=a/H$. With $\chi_w$ evaluated on the wall,
$$
 V_w=T_w'=\chi_w+\frac1{H(S+H)},\qquad
 \Delta_i=V_w-V_i=\frac{Sc_i-H}{Hc_iF}.
$$
Require $\Delta_i>0$ for incident streams. On two identical faces the outgoing normal tractions cancel as vectors, while absorbed energies add. The mass parameter per face and the wall radiation obey
$$
 \mu_w'=-\sum_i M_i\Delta_i,\qquad
 Y'=\sum_i M_i\Delta_i\,\frac{S-H c_i}{2F}.
$$
The local flux and pressure per face are $\sum_i\rho_i(Sc_i-H)(S-Hc_i)/F$ and $\sum_i\rho_i(Sc_i-H)^2/F$. Substitution reproduces the moving mass law and the energy input $Y'=2a^5 J_{\rm wall}/H$. No reflecting or returning stream is included.

Beyond first radial reception the physical annulus has $T\ge T_w(x)$. In $\eta=T-T_w$ integrate $\mu_T,\chi_T$ from $\mu_w,\chi_w$ at $\eta=0$. Only $\chi-\chi_w$ enters $d\eta_i/dx$. Any regular continuation across the absorbing wall used in quadrature fixes an auxiliary time origin at each radius. The interior equations need no external matter data when all characteristics there exit transversely.

## A signed test for directional spread

Along each characteristic $dp_i/dx=-p_iG_i$. For a differentiable convex $\phi$ set $h(p)=\phi(p)-p\phi'(p)$. It is nonincreasing for $p\ge0$. The local balance is
$$
 \partial_x\sum_i M_i\phi(p_i)+\partial_T\sum_i M_iV_i\phi(p_i)
 =\frac{1}{4f^2}\sum_{ij} M_iM_j(d_i-d_j)[h(p_i)-h(p_j)]\le0 .
$$
The inequality follows because $d_i$ increases with $p_i$ at fixed event. Equality holds for $\phi=1$ and $\phi=p$. The second case counts angular momentum **magnitudes**. For $\phi=p^2$ the loss, defined as minus the right side, is
$$
 \mathcal D=\sum_{i<j}\frac{M_iM_j(c_i-c_j)^2(c_i+c_j)(1-c_ic_j)}
 {2F f^2 c_i c_j}
 \ \ge\ \frac{\sqrt 2\,M^2}{F f^2}\,{\rm Var}_M(c)^{3/2}.
$$
For $M>0$ use weights $M_i/M$. Apply $(a+b)/(2ab)\ge1$ and $1-ab\ge|a-b|$ for $0<a,b\le1$ and average the cube of the difference of two independent draws. Its mean is at least $(2\,{\rm Var}_M(c))^{3/2}$ by Jensen's inequality. The loss vanishes in vacuum and is strictly positive for overlapping distinct directions of positive weight.

For a finite comparison end the domain on the outgoing radial null surface $u=u_*$ through a chosen final wall event at $x=X$. Its upper edge has speed $\chi$. The lower edge follows the radial launch front until first radial receipt and then the wall. Integrating the balance gives
$$
 \int_{\rm wall}\sum_i M_i\Delta_i\phi(p_i)\,dx
 +\int_{u_*}\sum_i M_i(V_i-\chi)\phi(p_i)\,dx
 \ \le\ 4 e^3\int_0^{s_*}\sum_i bJ_{e,i}\phi(\ell_i/b)\,ds ,
$$
where $s_*$ labels the emission of that last radial marker. For $\phi=p^2$ the gap is the area integral of $\mathcal D$. The second output integral accounts for particles crossing the final null cut before reaching the receiver. For $\phi=1$ the two output terms are $8-\mu_w(X)$ and $\mu_w(X)-\mu_e(s_*)$. This comparison concerns integrated weights across both boundaries. It imposes no narrowing at a fixed reception time and describes no entropy generation by collisions.

Run **python3 -IB flow.py** with SymPy. The script projects the warped-product Einstein tensor, checks geodesic and receiver equations, factors the pair kernel and tests the signed balance on 385 exact rational mixtures. These local checks do not estimate errors in a trajectory solver.

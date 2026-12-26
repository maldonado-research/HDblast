# Geometry and transport with angular momentum

[Study](README.md) · [Symbolic checks](geometry.py) · [Stationary source junction](../HDBLAST_JOINT_EMISSION_20261219/junction_check.md)

The energy crossing a spherical surface and the normal pressure on it differ for oblique radiation. In five dimensions one can retain both in the exact geometry for a special collisionless distribution. General angular distributions also require a transport equation. This note checks the local field equations for both descriptions.

Use unit anti-de Sitter radius and $G_{ab}-6g_{ab}=6T_{ab}$. The unit three-sphere has metric $d\Omega_3^2$. Restrict to a smooth untrapped region, with $r>0$, $f=1+r^2-\mu/r^2>0$. Angles within the tangent three-space are populated isotropically. The beam may have angular momentum even though angular currents vanish by symmetry.

## A family with one outward cosine at each event

Let $s$ label the emission time at radius $e$. Set $f=f(s,r)$ through $\mu=\mu(s)$ and choose a squared impact parameter $L=L(s)\ge0$. Put
$$
 c(s,r)=\sqrt{1-L f/r^2}>0,\qquad C(s)=c(s,e).
$$
Use the metric
$$
 g=-f B^2 ds^2-\frac{2B}{c}ds\,dr-\frac{L}{r^2 c^2}dr^2+r^2d\Omega_3^2,\qquad
 B(s,e)=\frac{1}{\sqrt{f(s,e)}},\qquad
 B_r=\frac{L'-\mu' L^2/r^4}{2r^2 c^3}.
$$
Primes denote $s$ derivatives. Take $B>0$. The determinant of the first block is $-B^2$, and $g^{rr}=f$. Constant-$s$ surfaces carry the particle histories. When $L>0$ their normal is spacelike since $g^{ss}=L/(r^2 B^2 c^2)>0$. The individual particles are null even though their projections to the radial plane are timelike.

Choose one normalization of the affine momentum $k$ on each trajectory:
$$
 k^s=0,\quad k^r=c,\quad k^i=\frac{\sqrt L}{r^2}\omega^i,\quad
 k_s=-B,\quad k_r=-\frac{L}{r^2c},
$$
where $\omega$ is a unit tangent to a great circle, parallel transported in the unit sphere metric, and $i$ is angular. Rescaling the momentum by a constant on a ray preserves this trajectory. The angular part gives $L/r^2$ to $k^2$ and the radial block gives its negative. Substitution into $\Gamma^s_{rr}c^2+\Gamma^s_{ij}k^ik^j=0$ gives the stated $B_r$ for $L>0$. The radial geodesic equation is $c\,c_r+\Gamma^r_{rr}c^2+\Gamma^r_{ij}k^ik^j=0$. Both equations hold with that $B_r$. The choice extends to open radial intervals with $L=0$, where $B_r=0$.

The kinetic stress is $T_{ab}=W\langle k_a k_b\rangle_\omega$ with
$$
 W=-\frac{\mu'}{4r^3Bc}.
$$
Require $\mu'\le0$. The measure selecting one angular momentum magnitude and all directions is a cold angular stream. The momentum scale can be distributed along the same directions with an identical integrated stress. The uniform measure on position and unit tangent direction on the sphere is invariant under great-circle motion. The remaining continuity equation is $\partial_r(B r^3 c W)=0$ since $k^s=0$ and the volume factor is $Br^3$ times the unit spherical volume factor. This describes a collisionless measure solution wherever the ray map stays regular. It does not assert smoothness of a phase-space density across the selected cone.

In the static frame at fixed $r$ the particle energy is $1/\sqrt f$ and its outward cosine is $c$. The energy density, outward flux, normal pressure and each tangential pressure are
$$
 \rho=W/f,\qquad J=\rho c,\qquad P=\rho c^2,\qquad P_\perp=\rho(1-c^2)/3 .
$$
They give zero trace. For the chosen coupling the required curvature is $\mathrm{Ric}_{ab}+4g_{ab}=6T_{ab}$. In the script the radial stress block is generated from the vector $c\,g_{ar}$, and the covariant angular block is $WL\,g^{\rm unit}_{ij}/3$. The full five-dimensional curvature calculation gives zero residual in all 25 entries for general $\mu(s)$, $L(s)$ and the specified $B_r$. A vanishing $B$ or $c$ ends this chart. The calculation gives no continuation across intersecting streams.

## Flux at the boundaries

An observer with outward speed $v$ relative to the static frame has $\gamma=(1-v^2)^{-1/2}$ and $\beta=\sqrt f\,\gamma$. The unit velocity and outward normal in the $(s,r)$ plane are
$$
 U=\left(\frac{\beta(1-v/c)}{Bf},\beta v\right),\qquad
 n=\left(\frac{\beta(v-1/c)}{Bf},\beta\right).
$$
The observer measures
$$
 J_U=-T_{Un}=\gamma^2\rho(1-vc)(c-v),\qquad
 P_U=T_{nn}=\gamma^2\rho(c-v)^2 .
$$
For absorption on first encounter from the inside require $c>v$. When $c=v$ the surface is tangent to the particle motion in the radial plane. In particular a formal extension of the signed flux to $c<v$ does not describe arrival from inside. For a superposition of streams compute the two stresses by adding contributions in this frame.

At the stationary emitter, $s$ is proper time, $b=\sqrt{f(s,e)}$, $J_e=-\mu'/(4e^3 b)$ and $P_e=C J_e$. With a vacuum core of zero mass and $A_e=\sqrt{1+e^2}$ the [junction](../HDBLAST_JOINT_EMISSION_20261219/junction_check.md) becomes
$$
 \Sigma=\frac{A_e-b}{2e},\qquad \Sigma'=-J_e,\qquad
 P_e=\frac{3b}{e}p_e-2\Sigma^2-\frac{e\Sigma}{A_e}.
$$

For a wall of radius $a(t)$ and age $t$, write $H=\dot a/a$, $z=1/a$, $S=\lambda+R$, $\lambda=9/8$, and $R$ for absorbed radiation density. Two identical interiors and a perfectly absorbing wall give
$$
 \beta=aS,\quad v=H/S,\quad H^2=S^2-1-z^2+\mu z^4,\qquad
 \dot R=2J_U-4HR .
$$
The last equation counts both faces, with pressure work included. Thus for $Y=a^4R$ the wall energy per unit solid angle satisfies $d(Y/a)=2a^3J_U\,dt-(Y/a)d\log a$. In the single-stream chart $\dot s=U^s$ and $\dot\mu=\mu'U^s$. Projection onto the moving surface gives
$$
 \dot\mu=-4a^3(\beta J_U+\dot a P_U),\qquad
 \dot H=-4SR+z^2-2\mu z^4-2P_U .
$$
The mass equation also holds in general spherical symmetry by $\partial_A\mu=4r^3(T_A{}^B-\delta_A^B\,{\rm tr}_2 T)\partial_B r$, with $A,B$ here denoting radial-plane indices. Differentiating the Friedmann relation at $H\ne0$ gives the expansion equation. A check valid also at a turning point uses the projected Einstein equation
$$
 \nabla^2r(U,U)=-r-\mu/r^3-2rP_U .
$$
Indeed $G_{nn}=-3\nabla^2r(U,U)/r-3(1-f)/r^2$. The mixed temporal curvature of the wall with normal toward increasing radius is then
$$
 K^t{}_t=\frac{\ddot a+a+\mu/a^3+2aP_U}{\beta}
        =S-4R=\lambda-3R,
$$
as required by the temporal Israel condition. This checks the pressure term independently of dividing by $H$. In particular $x=S+H$ satisfies
$$
 \dot x=2(\lambda^2-1)-2(x-\lambda)^2-z^2+2(J_U-P_U).
$$
The last term vanishes in the pure radial limit. It is nonnegative for incident massless rays since $J_U-P_U=\gamma^2\rho(c-v)(1+v)(1-c)$.

## General transport in outgoing null coordinates

To describe several directions at the same event, use a different retarded coordinate $u$ with metric
$$
 g=-A^2 f du^2-2A\,du\,dr+r^2d\Omega_3^2,\qquad A=\exp\psi,\qquad A(u,e)=1.
$$
In this section both $\mu$ and $A$ may vary in $u,r$. The emitter proper clock satisfies $ds=b\,du$ at the source. In the static frame at each event, brackets $[\rho\,g(c)]$ denote summation or integration over the occupied directions. Direct projection gives
$$
 \psi_r=2r T_{rr}=\frac{2r}{f}[\rho(1-c)^2],\qquad
 \mu_r=-4r^3T_u{}^u=4r^3[\rho(1-c)],\qquad
 \mu_u=4r^3T_u{}^r=-4r^3Af[\rho c].
$$
As a consistency check, a single cosine $c>0$ specifies $dr/du=Afc/(1-c)$ when $c<1$. The two mass derivatives give zero total mass derivative on that ray. A spread of directions need not have this property. The wall clock in null coordinates is $\dot u=1/[Aa(S+H)]$.

For nonradial particles let $\ell$ be the magnitude of angular momentum, $p=-k_r>0$ in the null chart, and
$$
 K=\frac12\left(fp+\frac{\ell^2}{r^2p}\right)=-k_u/A,\qquad E=K/\sqrt f,\qquad p=E(1-c)/\sqrt f .
$$
Here $\ell$ is a conserved momentum, while the squared impact parameter used above includes a choice of momentum normalization. The Hamiltonian $AK$ with coordinate $r$ and conjugate momentum $-p$ gives
$$
 V_r=\frac{dr}{du}=\frac A2\left[\frac{\ell^2}{(rp)^2}-f\right],\qquad
 V_p=\frac{dp}{du}=A\left(\psi_rK+\frac{f_r p}{2}-\frac{\ell^2}{r^3 p}\right).
$$
The ray field has zero divergence in $(r,p)$. The invariant mass-shell measure in four spatial dimensions is $4\pi\ell^2\,dp\,d\ell/(r^3p)$ after averaging tangent directions. This follows from $d^4k/E$ in the static frame by changing radial momentum $Ec$ to $p$, with absolute derivative $E/p$. Absorb the factor $4\pi\ell^2$ into a density $h$ so the Vlasov equation is $h_u+\partial_r(V_r h)+\partial_p(V_p h)=0$. With all integrals below over $dp\,d\ell$, the radial constraints become
$$
 \psi_r=\frac{2}{r^2}\int p h,\qquad \mu_r=4\int K h .
$$
A strictly outward radial beam has $p=0$ and must be included separately. Its density is $D(u)/(r^3A^2 f)$ by transport along constant-$u$ rays. It contributes only to the time equation among these three metric equations.

## Propagation of the time equation

Let $Z=\mu_u+4\int K V_r h+4D/A$. The Einstein time equation requires $Z=0$. For smooth transport with vanishing momentum boundary terms,
$$
 \left(\partial_u+V_r\partial_r+V_p\partial_p\right)K
 =-\frac{p\,\mu_u}{2r^2}-\psi_r K V_r .
$$
Differentiate the radial mass constraint in $u$ and use the Vlasov equation. Integration by parts gives
$$
 \partial_r\left(\mu_u+4\int K V_r h\right)
 =-\,\psi_r\left(\mu_u+4\int K V_r h\right).
$$
Consequently $\partial_r(AZ)=0$. Enforcing the time equation at the emitter propagates it along the null slice. With stress conservation the remaining angular equation follows from the contracted Bianchi identity. Indeed an Einstein residual supported only on the angular block with equal mixed angular entries $q$ has radial divergence $-3q/r$. The general argument presumes a regular solution and appropriate boundary data. It does not prove existence or smoothness for arbitrary simultaneous angular streams.

## Independent verification

Run **python3 -IB geometry.py** with SymPy 1.14. The program computes all Christoffel symbols and Ricci components from the metric and its first and second derivatives. Stereographic angular coordinates put any chosen point at the origin, where the first angular derivatives of the metric vanish and the second derivatives equal $-r^2\delta_{ij}\delta_{kl}$ for angular derivative indices $i,j$ and angular metric indices $k,l$. The check keeps both time and radial derivatives. It also computes the null-chart gravitational projections, phase-volume identity, energy transport, observer boosts, moving mass law and temporal junction. The identities concern regular points. Matching at a jump, a caustic, an unpopulated angular branch or a reflecting boundary requires its own analysis.

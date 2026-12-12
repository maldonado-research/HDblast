# How crossing radiation changes the two clocks

An isolated outgoing pulse can use one mass function of retarded time. Once the receiver sends energy back, a ray can cross the returning stream before reaching the shell. The same outgoing ray can then have different local masses at its two ends. A useful check follows from the gravitational field equations without choosing a pulse or an absorption law.

## The mass at each point

Use double-null coordinates in one gap with $U$ retarded and $V$ advanced. In the dimensionless normalization $G_{ab}-6g_{ab}=6T_{ab}$, set

$$
ds^2=-\Omega^2 dU\,dV+r^2d\Omega_3^2,\qquad
\Phi=-4r_Ur_V/\Omega^2=1+r^2-M/r^2,
$$

where subscripts denote partial derivatives. Assume $r_U<0<r_V$ and two separately conserved radial streams with only $T_{UU}=p(U)/r^3$ and $T_{VV}=q(V)/r^3$ nonzero, $p,q\ge0$. Here $p,q$ are flux functions. In [the surface equations](donor.md) the areal radius is called $\rho$, the mass $M$ is called $\mu$ and the timelike tangent is called $U$. In this note $U$ labels an outgoing light ray. The stress tensor is an effective model of null dust. It cannot fix the sign of a coherent drive.

[Minamitsuji and Sasaki](https://arxiv.org/html/gr-qc/0312109) give the five-dimensional local mass, its flux law and the two-stream consistency equation in their HTML Eqs. 14–16 and 48–51. They specialize their explicit solution to a single stream. In our units their equations give

$$
M_U=2p\,\Phi/r_U,\qquad M_V=2q\,\Phi/r_V,\qquad
\partial_V(r_V/\Omega^2)=-2q/(r^2\Omega^2).
$$

Differentiating the first equation using the third gives the mixed derivative

$$
M_{UV}=\frac{16pq}{r^2\Omega^2}
       =-\frac{M_U M_V}{r^2\Phi}\ge0.
$$

Thus $M_V\ge0$ on a future outgoing ray and $M_U\le0$ on a future inward ray. Crossing reduces the magnitude of the outgoing mass decrement and enhances the inward mass increment in this untrapped region.

## Bounds from the endpoints alone

Let the donor and wall endpoints of **one ray** have radii $R<a$ and masses $M_s,M_w$. Set $D=M_w-M_s\ge0$ and $h(r)=r^2+r^4$. For an outgoing ray the transport factor is

$$
A=\frac{(\Phi/r_U)_w}{(\Phi/r_U)_s}
=\exp\left[-\int_s^w\frac{dM}{h(r)-M}\right].
$$

When $p>0$, $A=M_U(w)/M_U(s)$. On an inward ray, use the endpoints of that inward ray instead and define

$$
C=\frac{(\Phi/r_V)_s}{(\Phi/r_V)_w}
=\exp\left[-\int_w^s\frac{dM}{h(r)-M}\right].
$$

When $q>0$, $C=M_V(s)/M_V(w)$. The ratios of geometric quantities stay defined for test rays of zero intensity by the null constraints. Replacing $h(r)$ in the integrals by its two endpoint values and integrating in $M$ gives, for $h(R)>M_w$,

$$
1-\frac{D}{h(R)-M_s}\le A\le1-\frac{D}{h(a)-M_s},\qquad
1+\frac{D}{h(a)-M_w}\le C\le1+\frac{D}{h(R)-M_w}.
$$

For proper time $\lambda$ on either surface let $v=dr/d\lambda$ and $\beta=\sqrt{v^2+\Phi}$. Timelike normalization gives $2r_U\,dU/d\lambda=v-\beta$ and $2r_V\,dV/d\lambda=v+\beta$. Consequently, with $B_{s\pm}=\beta_s\pm v_s$ on the gap side of the donor and $B_{w\pm}=a(1+e\pm H)$ on the wall (called $B_\pm$ and $W_\pm$ in the surface equations),

$$
\frac{ds}{d\tau}=A\frac{B_{s+}}{B_{w+}},\qquad
\frac{d\tau_{\rm departure}}{ds_{\rm hit}}=C\frac{B_{w-}}{B_{s-}} .
$$

The first ratio pairs donor emission time with wall reception time. The second pairs wall emission with donor absorption. To compare powers measured at the two ends of a ray, the clock ratios enter quadratically. When the opposite stream is absent the corresponding factor is exactly one.

## Checks against the literature

**Thin pulses.** [Di Filippo, Kubizňák and Srinivasan (2026), §II, Eq. 6](https://arxiv.org/html/2604.27980#S2.E6) derive the Dray–'t Hooft–Redmount product rule in arbitrary dimension. For two transparent thin null shells with vacuum regions between them, at common crossing radius $r$ the past and future metric functions obey $\Phi_0\Phi_f=\Phi_1\Phi_2$. If $\Delta_i=M_i-M_0$ are the signed mass jumps from the past region, substitution yields

$$
M_f=M_0+\Delta_1+\Delta_2-\frac{\Delta_1\Delta_2}{r^2\Phi_0}.
$$

For opposite signs the correction is positive, agreeing with the smooth mixed derivative. This geometric check assumes the thin-shell junctions are admissible. It does not import the paper's higher-curvature field equations or its conclusions about black-hole interiors.

**Flux and pressure at the wall.** Write $F=2T_{UU}(dU/d\tau)^2$ and $L=2T_{VV}(dV/d\tau)^2$, combining equal contributions from the two faces. The net power per area is $F-L$ while the summed normal pressure is $F+L$. The local mass law requires

$$
\dot M_w=-2a^4[(1+e+H)F-(1+e-H)L].
$$

This is [Minamitsuji and Sasaki's mass balance](https://arxiv.org/html/gr-qc/0312109#S2.E37) with $T_{UV}=0$. The flux and pressure distinction also appears in [Langlois and Sorbo, Eqs. 11–13 and 74–75](https://arxiv.org/html/hep-th/0306281). For $F=L$ there is zero net heating from the beams and $\dot M_w=-4a^4HF$. A prescription using only the difference of the two powers would miss this pressure effect.

For the Friedmann coefficient we use the angular junction $\beta_w/a=1+e$, consistent with [Langlois, Sorbo and Rodríguez-Martínez, Eq. 9](https://arxiv.org/html/hep-th/0206146). Multiplying the two null junctions in Minamitsuji and Sasaki's HTML Eqs. 34–35 gives $\kappa_5^4(2\sigma\rho+\rho^2)/36$ for the matter term. Their displayed HTML Eq. 36 (PDF Eq. 2.34) prints a denominator of 18 there. Using the junction directly gives $e(2+e)$ at unit tension and $\kappa_5^2=6$.

The earlier [HDblast calculation](https://zenodo.org/records/25110959) and [prescribed return test](https://github.com/maldonado-research/HDblast/issues/157#issuecomment-7643570103) motivate these comparisons. During transport the coefficient of $a^{-4}$ in the constraint is the mass evaluated at the wall. Identifying it with the material radiation density on the wall would count different contributions as one. The bounds above test the null-dust geometry. They leave the microscopic interaction, absorption by the donor and any production of hot matter as separate physical questions.

## What does the donor absorb?

A dust shell can gain internal energy and recoil even when its tangential pressure is zero. In a four-dimensional charged Vaidya example, [Gralla](https://arxiv.org/html/2510.18839#S2.E45) finds in Eqs. 27–28 and 44–45 that $dm/ds=(dV/ds)^2\,dM/dV$ at fixed charge. This is a useful check on the two clock factors. The shell energy $m$ includes internal energy in its own frame. Its increase alone gives no count of newly created particles. In a five-dimensional model [Gergely and Keresztes, Eq. 27](https://arxiv.org/html/hep-th/0601217#S3.E27) interpret absorbed radial radiation as dust on an asymmetric brane. [Keresztes, Képíró and Gergely, Eq. 9](https://arxiv.org/html/hep-th/0603223) allow partial transmission and explicitly omit reflection. Neither treatment determines the absorption probability of the present emitter.

A possible test of finite storage would keep the original oscillator power $P_0$ and add a pressureless reservoir $U_d$ on the donor, initially empty. Measure powers per unit solid angle on the donor clock. For incident return power $P_-$, set

$$
\frac{dU_d}{ds}=P_--\Gamma U_d,\qquad P_+=P_0+\Gamma U_d.
$$

Permanent retention corresponds to $\Gamma=0$. A positive rate would return energy to the gap, changing both the donor recoil and the possible duration of illumination. The extra power would require a separate rule for its phase and coupling at the receiver. This proposed variation has no rate fixed by the cited studies.

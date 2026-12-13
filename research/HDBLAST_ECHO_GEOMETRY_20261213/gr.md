# A local five-dimensional geometry after the incident signal

Once the prescribed incident amplitude vanishes, the shell can still radiate toward smaller bulk radius. Its homogeneous equations admit a **local solution of the five-dimensional Einstein and Israel equations** with two identical interiors filled by ingoing radial null dust. The mass function is fixed along the shell by the returned power. The temporal junction condition remains valid at a turn.

We use the [finite channel](../HDBLAST_FINITE_CHANNEL_20261213/enclosures.md), the [signed wave stress](../HDBLAST_MANY_WAVES_20261213/model.md) and the [earlier mass balance](https://github.com/maldonado-research/HDblast/blob/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_RETURN_FEEDBACK_20261212/donor.md). The matching follows [Israel](https://doi.org/10.1007/BF02710419) and the two-face flux convention of [Langlois, Sorbo and Rodríguez-Martínez](https://arxiv.org/abs/hep-th/0206146). We assume a round timelike shell with homogeneous isotropic **effective** stress. Spatially averaging a mode energy does not establish that its pointwise stress has this symmetry.

## 1. Shell data and exact constraint

Dots denote proper time $t$ on the shell, $a>0$ its areal radius, $H=\dot a/a$, $\alpha=a/a_0$. Use unit anti-de Sitter radius, bulk coupling $\kappa_5^2$ and tension $\sigma=6/\kappa_5^2$. The matter density $e$ and pressure $p$ are in units of $\sigma$ and exclude the tension. Write $r_X$ for the channel density, $u=\dot\phi$ and $\widetilde{\mathcal T}$ for wave and charge density **minus** three times their pressure. Thus
$$
 \begin{aligned}
 e&=V+u^2/2+r_X+\widetilde r,\\
 p&=-V+u^2/2+r_X/3+(\widetilde r-\widetilde{\mathcal T})/3,\\
 \mathcal W&=3(e+p)=3u^2+4r_X+4\widetilde r-\widetilde{\mathcal T}.
 \end{aligned}
$$
The signed quantities are $\widetilde r=r_+-\xi H^2$ and $\widetilde{\mathcal T}=\mathcal T_+-2\xi(\dot H+2H^2)$. In the reduced model both signed contributions vanish. Internal channel work cancels in the total energy law. The power leaving the shell after the incident file is $P_r=(b_su)^2\ge0$ with $j=0$, including both faces.

Take a regular post-input solution of
$$
 \begin{aligned}
 H^2+a^{-2}&=e(2+e)+M/a^4,\\
 \dot e&=-H\mathcal W-P_r,\\
 \dot H&=a^{-2}-2M/a^4-(1+e)\mathcal W-P_r,\\
 \dot M&=2a^4(1+e-H)P_r .
 \end{aligned} \tag{1}
$$
Here $M$ is the gap mass parameter on either face. The last three equations preserve the first by differentiation, including at $H=0$. The geometric construction uses **$\Delta=H^2+a^{-2}-e(2+e)-M/a^4=0$ exactly**. The exactly constrained contact option in the earlier calculation supplies this choice. A small nonzero residual allowed in a numerical enclosure does not satisfy the exact junction with that same mass. The construction requires solutions of the underlying equations. Independent choices of acceleration and force errors inside an enclosure need not supply such a solution.

Define $B=1+e-H$. Subtracting the rate equation from the density equation cancels the two power terms and gives
$$
 \boxed{\dot B=B\,3(e+p)-a^{-2}+2M/a^4.} \tag{2}
$$
Use the branch $1+e>0$, $B>0$. We work in a neighborhood of the shell with $f(v,a)>0$ as defined below. These conditions follow, for example, from $1+e>|H|$, as on the contracting prefixes with $|H|\le.03$ and $e\ge-\xi H^2$. The identities hold on smooth segments and by one-sided limits at regular joins.

## 2. Bulk metric, clocks and orientation

On each side retain the region locally toward smaller radius. In advanced coordinates use
$$
 g=-f(v,r)\,dv^2+2\,dv\,dr+r^2d\Omega_3^2,\qquad
 f=1+r^2-\frac{M(v)}{r^2}.
$$
Here $v$ is bulk advanced time. Define the embedding $(v(t),a(t))$ and the mass function on the swept interval by
$$
 \beta=\sqrt{\dot a^2+f(v,a)}=a(1+e),\qquad
 \dot v=\frac1{\beta-\dot a}=\frac1{aB},\qquad M(v(t))=M(t).
$$
The positive root uses the constraint and the branch in Section 1. This choice gives $-f\dot v^2+2\dot a\dot v=-1$ and $\dot v>0$, so the mass is single valued. With the channel clock $ds=dt/\alpha$,
$$
 \frac{dv}{ds}=\frac1{a_0B},\qquad \frac{dt}{a}=\frac{ds}{a_0}.
$$
In particular a null path on the shell along a great circle accumulates angular length $\Delta s/a_0$. The wave clock in the earlier matter equations is $\eta=\lambda s$.

Use signature $(-++++)$. The unit future tangent at fixed angle and unit normal into the retained copy are
$$
 U^A=(\dot v,\dot a,\mathbf 0),\qquad
 n_A=(\dot a,-\dot v,\mathbf 0),\qquad n^A=(-\dot v,-\beta,\mathbf 0).
$$
They satisfy $n\cdot U=0$ and $n^2=1$. For the future ingoing null covector $\ell=-dv$ one has $\ell^\sharp=-\partial_r$, $\ell(U)=-\dot v$, $\ell(n)=\dot v$.

## 3. A check of the signed flux

With cosmological constant $-6$, substitution gives
$$
 G_{AB}-6g_{AB}=\kappa_5^2 T_{AB}
 =\frac{3M_{,v}}{2r^3}\ell_A\ell_B .
$$
For example the two-dimensional radial metric has $\Gamma^r_{vv}=(ff_{,r}-f_{,v})/2$. In the warped product Ricci tensor the extra $v$ derivative enters as $-3 f_{,v}/(2r)$ in the $vv$ component and has zero trace. The constant-mass terms solve the vacuum equation. From (1),
$$
 M_{,v}=2a^5B^2P_r\ge0,\qquad
 T(n,U)=-\frac{3M_{,v}\dot v^2}{2\kappa_5^2 a^3}=-\frac{\sigma P_r}{2},
 \qquad T(n,n)=\frac{\sigma P_r}{2}.
$$
Thus each face has nonnegative null dust density. The shell loses energy while the interior mass increases. With induced metric $h$, derivative $D$ and surface stress
$$
 S_{ab}=\sigma[(e+p)U_aU_b+(p-1)h_{ab}],
$$
the reflected junction gives $D^a S_{ab}=-2T(n,\partial_b)$, with $\partial_b$ tangent to the shell. Contracting with $U^b$ yields $-\sigma(\dot e+H\mathcal W)=-2T(n,U)$, reproducing (1). The factor two counts the two identical copies.

## 4. Both Israel conditions, including the turn

Define $K_{ab}=g(\nabla_{\partial_a} n,\partial_b)$ on one copy. Under reflection symmetry the Israel equation in this orientation is
$$
 K_{ab}=-\frac{\kappa_5^2}{2}\left(S_{ab}-\frac{S}{3}h_{ab}\right)
 =-(1+e)h_{ab}-\mathcal W U_aU_b,\qquad S=\sigma(-e+3p-4).
$$
The angular components directly give $K^i{}_j=(n^r/a)\delta^i_j=-(1+e)\delta^i_j$. For the temporal component the acceleration is radial and orthogonal to $U$, so $\nabla_U U=-K_{tt}n$. Its advanced component and $\Gamma^v_{vv}=f_{,r}/2$ give
$$
 \begin{aligned}
 K_{tt}
 &=\frac{\ddot v}{\dot v}+\frac{f_{,r}(v,a)}2\dot v\\
 &=-H-\dot B/B+(1+M/a^4)/B\\
 &=-H-\mathcal W+(1+a^{-2}-M/a^4)/B
 =1+e-\mathcal W .
 \end{aligned}
$$
The final line uses (2) and $1+a^{-2}-M/a^4=B(1+e+H)$. Neither step divides by $H$. This verifies the independent temporal equation at a regular zero as well as away from it.

For a future **null tangent to the timelike shell** normalized by $-U\cdot k=1$, write $k=U+q$ with $q$ a unit spatial tangent. Then
$$
 \boxed{K_{kk}=-3(e+p).}
$$
For another normalization multiply by $(U\cdot k)^2$. Reversing the normal reverses the sign. A pure tension makes no contribution to this contraction.

This construction fixes a local bulk geometry on the advanced-time interval covered by the solution. A simultaneous incident beam would require additional stress. The construction leaves open the source before cutoff, the inner boundary or center, any interaction with earlier radiation, and the global causal structure. The null dust records power and carries no prescribed coherent phase. Neither local matching nor the sign of $K_{kk}$ alone proves a global light path, sustained expansion or a cosmological origin.

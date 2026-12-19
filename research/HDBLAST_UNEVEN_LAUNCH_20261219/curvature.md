# A covariant check at the first nontrivial derivative

Suppose that the [regular spherical launch conditions](../HDBLAST_TIDAL_BENDING_20261219/extension.md) hold, including a stiff emitter, normal emission, **exactly** anti-de Sitter interior and scalar degree $\ell\ge2$. Strengthen the one-sided regularity to $C^4$ for the gap metric and $C^2$ for the dust, up to the front and corner, in a differentiable perturbation with sufficiently smooth emitter data. The gap metric still need only be $C^1$ across the front. We show directly from curvature transport that the linear emissivity perturbation $F_1(0)$ must vanish. This argument tests the value at launch only.

## What can jump across the front?

At the cut put $k=U+n$ and $l=U-n$, so $k\cdot l=-2$. Extend $k$ affinely along the outgoing generators and parallel transport $l$ and the orthonormal cut frame $e_i$ along $k$. Use $[\,\cdot\,]$ here for the **active minus vacuum** difference across the light front. The emitter jump is separate. We retain terms through first order. The previous cut result gives a round cut, unperturbed normals and
$$
 \xi=\dot\xi=V=\delta\Sigma=0
$$
there, with $V$ the tangential velocity potential. The front geometry and connection therefore agree with the spherical vacuum to this order. In a frame with the angular connection zero at the evaluation point,
$$
 \nabla_i k=2\alpha e_i,\qquad \nabla_i l=2\beta e_i,\qquad
 \nabla_i e_j=\delta_{ij}(\alpha l+\beta k).
$$

The common connection has common tangential derivatives. Consequently $[R_{abcd}]=0$ if either antisymmetric pair is tangent to the front. The only independent jump is
$$
 H_{ij}=[R_{l i l j}].
$$
Its trace need not be uniform on the sphere. Write $\nabla_p R_{abcd}$ for a component of the derivative tensor, without differentiating the frame. The cyclic Bianchi identity gives
$$
 \nabla_k R_{l i l j}=\nabla_l R_{k i l j}+\nabla_i R_{l k l j}.
$$
Symmetrize in $i,j$. The symmetric part of the first term on the right is
$$
 -\nabla_l {\rm Ric}_{ij}
 +\sum_a(\nabla_a R_{l i a j}+\nabla_i R_{a l a j}),
$$
where $a$ runs over the three screen directions. This follows from the Ricci contraction using $g^{kl}=-1/2$ and a second Bianchi identity. The Ricci derivative vanishes on each side since the dust contribution is $6\rho L_iL_j$ with both factors $L_i,L_j$ zero at the front, and the cosmological term is parallel.

In order, the jumps of the two summed angular terms and of $\nabla_i R_{l k l j}$ are
$$
 -2\alpha H_{ij},\qquad
 \alpha H_{ij}-\alpha\delta_{ij}\operatorname{tr}H,\qquad
 -2\alpha H_{ij}.
$$
For example the first sum differentiates a zero component jump, then subtracts the frame derivatives in slots three and four, giving $-3\alpha H_{ij}+\alpha H_{ij}$. Thus
$$
 kH_{ij}=-3\alpha H_{ij}-\alpha\delta_{ij}\operatorname{tr}H.
$$
At the cut the vacuum side is isotropic and the active trace-free part vanishes by the emitter identity for $\mathcal W_-$. It follows that $H^{\rm TF}=0$ along the front. No assumption about a separately prescribed gravitational discontinuity was needed.

## Two derivatives of the other null curvature

Set $B_{ij}=(R_{k i k j})^{\rm TF}$. Its jump vanishes. The identity
$$
 \nabla_l R_{k i k j}=\nabla_k R_{l i k j}+\nabla_i R_{k l k j}
$$
also has zero jump, since the $k$ derivative preserves the frame and no single angular frame replacement on the right produces $H$. For the second derivative, let $\nabla^2_{pq}R$ denote the tensor Hessian, including the connection on the derivative slot $q$. Commuting the derivatives and using Bianchi on the last pair gives
$$
 \begin{aligned}
 \nabla^2_{ll}R_{k i k j}
 &=\nabla^2_{kk}R_{l i l j}
   +\nabla^2_{kj}R_{l i k l}
   +\nabla^2_{ik}R_{k l l j}
   +\nabla^2_{ij}R_{k l k l}
   +\mathcal C_{ij}.
 \end{aligned}
$$
Here $\mathcal C$ consists of the commutators $[\nabla_l,\nabla_k]R_{l i k j}$ and $[\nabla_l,\nabla_i]R_{k l k j}$ in tensor notation. They are algebraic curvature products, isotropic because the curvature itself is isotropic in the screen on each side.

To check the derivative terms, their jumps in the order displayed are
$$
 \begin{aligned}
 &k^2 H_{ij},\qquad k(2\alpha H_{ij}),\\
 &2\alpha\, kH_{ij}-4\alpha^2H_{ij},\qquad
 8\alpha^2H_{ij}-\alpha\delta_{ij}[\nabla_l R_{k l k l}].
 \end{aligned}
$$
For the third term the $-4\alpha^2H$ comes from $\nabla_i k$ in the derivative slot. In the fourth, both curvature slots occupied by $k$ must be replaced by angular directions before the jump can contribute. This explains why a Hessian of an angle-dependent $\operatorname{tr}H$ does not occur. The only unknown transverse derivative is multiplied by $\delta_{ij}$. All four jumps have zero trace-free part.

The $kk$ and $kl$ Hessians of $R_{k i k j}$ have zero trace-free jump by parallel transport along $k$ and the first derivative result. Reversing $kl$ adds only a curvature product. The vacuum values are isotropic. Thus on the active side the $UU$ Hessian projection has zero trace-free part at the cut, since $U=(k+l)/2$.

The same holds for two proper-time derivatives **in the emitter frame**. At the cut the tangential acceleration and $K^+_{Ui}$ vanish, so in a nonrotating screen the first frame derivatives give only a radial boost. The acceleration term multiplies a radial derivative of $R_{k i k j}$, already isotropic. A second frame derivative can insert a single tilt, which vanishes by the odd number of angular slots in the spherical curvature, or a radial term, which is isotropic. Screen rotations preserve the zero trace-free lower derivatives.

## Comparison with the material response

The [surface equations](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md) with unchanged core give $\ddot\xi(0)=-F_1(0)$ and $\ddot V(0)=F_1(0)/2$. In the latter relation use $\dot V=-\delta\Sigma/(2\Sigma)-a\xi+j V/2$ and $\delta\dot\Sigma(0)=-\Sigma F_1(0)$. In particular $\dot V(0)=0$. The trace-free null Riemann contraction equals the corresponding Weyl contraction. Evaluating the emitter identity $\delta B_{ij}=6\Sigma(-3\xi+4V)(D_iD_jY)^{\rm TF}$ gives
$$
 0=\delta\ddot B_{ij}(0)
   =30\Sigma(0)F_1(0)(D_iD_jY)^{\rm TF}.
$$
The harmonic tensor is not identically zero and the density is positive. Therefore $F_1(0)=0$. This is a compatibility requirement for the specified preparation. It leaves open weaker regularity, nonspherical vacuum data and a core with gravitational perturbations.

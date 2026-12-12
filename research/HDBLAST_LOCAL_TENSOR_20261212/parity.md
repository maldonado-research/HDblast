# Compact transverse, trace-free tensors on a round three-sphere

Use the unit metric $g=d\chi^2+s^2\gamma$, where $s=\sin\chi$, $h=\cot\chi$ and $\gamma$ is the unit two-sphere metric. Let $0<a<\pi$. Assume a symmetric $L^2(S^3)$ tensor is zero almost everywhere for $\chi>a$, has zero trace and has zero divergence **on the whole sphere in the distributional sense**. This last condition includes the cap edge. Cutting off an arbitrary transverse, trace-free (TT) tensor can violate it.

## Separation on the two-spheres

Use a normalized real spherical harmonic $Y=Y_{jm}$, $J=j(j+1)$, $d=J-2$ and the angular covariant derivative $D$. Orient the three-sphere by $s^2 d\chi\wedge\epsilon$, with $\epsilon$ the area form of $\gamma$. Set

$$
X_A=\epsilon_A{}^B D_BY,\qquad
Z_{AB}=D_A D_B Y+\tfrac J2\gamma_{AB}Y,\qquad
X_{AB}=D_{(A}X_{B)} .
$$

The symmetrization includes a factor of $1/2$. Both angular tensors are trace-free. Their divergences are $-d D_A Y/2$ and $-d X_A/2$. Their squared norms on the two-sphere both equal $Jd/2$, while each angular vector has squared norm $J$. These identities follow by commuting derivatives with $\mathrm{Ric}(\gamma)=\gamma$ and integrating by parts.

The scalar harmonics, the gradient and rotated gradient vectors, and the two families of trace-free tensors are complete in their respective spaces. For vectors this is the Hodge decomposition with no harmonic one-forms on $S^2$. A trace-free symmetric tensor orthogonal to both tensor families is orthogonal to all symmetrized gradients, by the vector expansion of smooth test fields. Hence its divergence vanishes. In two dimensions divergence on trace-free tensors has invertible principal symbol at every nonzero covector, so the weak kernel is smooth. The integrated identity
$2\|D^A k_{AB}\|^2=\|Dk\|^2+2\|k\|^2$
on the unit two-sphere makes that kernel zero. The identity follows by expanding $|D_A k_{BC}-D_B k_{AC}|^2=2|\mathrm{div}\,k|^2$ and commuting derivatives in the cross term.

All components below are covariant coordinate components. At fixed $(j,m)$ write the odd and even parts in order $(\chi\chi,\chi A,AB)$ as

$$
(0,bX_A,cX_{AB}),\qquad
(fY,qD_A Y,wZ_{AB}-\tfrac12s^2 f\gamma_{AB}Y).
$$

The two parts are orthogonal, as are distinct $(j,m)$ sectors. The angular inversion about the pole gives eigenvalues $(-1)^{j+1}$ and $(-1)^j$, respectively. Angular decomposition preserves support in the cap. The divergence equations on $0<\chi<\pi$ hold weakly across $\chi=a$. Using $\Gamma^\chi_{AB}=-ss'\gamma_{AB}$ and $\Gamma^A_{\chi B}=h\delta^A_B$ gives

$$
 b'+2hb-\frac{d}{2s^2}c=0,\qquad
 f'+3hf-\frac{J}{s^2}q=0,\qquad
 q'+2hq-\frac f2-\frac{d}{2s^2}w=0 .
$$

Only equations attached to nonzero angular harmonics apply. At $j=0$ the only possibility is $f\propto s^{-3}$, which fails the $L^2$ condition unless zero. At $j=1$ the angular trace-free tensors vanish and $b\propto s^{-2}$ is likewise excluded. For the even dipole set $u=s^3 f/J$. Then $q=u'/s$ and $(su')'-u/s=0$. Square integrability gives $u/s^2,u'/s\in L^2(d\chi)$ and the equation gives $u''\in L^2$. Integration against $\bar u$ has zero boundary terms and yields $\int(s|u'|^2+|u|^2/s)=0$. There are no sectors below $j=2$.

## Potentials and the domain at the cap edge

For $j\ge2$ each parity has its own independent potential $u$. The divergence equations give all components from one scalar in each parity,

$$
 T(u):\quad b=u/s,\qquad c=2(su)'/d ,
$$

$$
 E(u):\quad f=Ju/s^3,\qquad q=u'/s,\qquad
 w=\frac{2s}{d}\left(u''+hu'-\frac{J}{2s^2}u\right).
$$

In particular recovery of $u$ uses only $sb$ or $s^3 f/J$ at the same radius, so $u$ vanishes outside the cap. Throughout, radial norms use $d\chi$.

* For $T$, the tensor norm gives $u/s$ and $u'+hu$ in $L^2$, hence $u\in H^1$ and $u$ has zero traces at the poles. The zero exterior forces $u(a)=0$. Thus the restriction belongs to $H^1_0(0,a)$.
* For $E$, the norm gives $sf,q,w/s\in L^2$, hence $u/s^2,u'/s,u''\in L^2$. The potential and its first derivative are continuous with zero traces at the poles. The zero exterior forces $u(a)=u'(a)=0$. The restriction belongs to $H^2_0(0,a)$.

Conversely these Sobolev spaces are the closures of smooth compactly supported radial functions in the stated norms. Zero extension gives the indicated regularity on $(0,\pi)$. The formulas for $T$ and $E$ are continuous into tensor $L^2$ by the one-dimensional Hardy inequalities near an endpoint,
$\|v/x\|_2\le 2\|v'\|_2$ and $\|v/x^2\|_2\le(2/3)\|v'/x\|_2$,
obtained by parts on smooth compactly supported tests and then by density. Here $x$ is the distance to the endpoint and $s$ is comparable to $x$ near either pole. Approximating fields vanish near the poles and the edge and are TT globally. Passing to $L^2$ limits preserves weak TT. This proves the converse, including the absence of a point or surface distribution in the divergence. The same argument on $(0,\pi)$ describes all global TT sectors.

## Curl and the harmonic basis

Define $(CH)_{ij}=\varepsilon_i{}^{kl}\nabla_k H_{lj}$ using the three-dimensional volume form. For smooth TT fields this tensor is symmetric, trace-free and divergence-free. The dual of its antisymmetric part involves only divergence and the derivative of the trace. Its trace vanishes by symmetry of $H$, and its divergence reduces to an antisymmetrized commutator that vanishes in constant curvature. Integration by parts makes $C$ formally self-adjoint on the closed sphere. With $\Delta=\nabla^k\nabla_k$, commuting once gives

$$
(C^2H)_{ij}=\nabla^k\nabla_i H_{kj}-\Delta H_{ij}
=3H_{ij}-\Delta H_{ij} .
$$

Indeed the curvature terms are $2H_{ij}+H_{ij}-g_{ij}\operatorname{tr}H$. Curl preserves $(j,m)$ and reverses parity. Its $\chi\chi$ component on $T(u)$ is $JbY/s^2$, which determines the whole even tensor. On $E(u)$ the $\chi A$ component is

$$
\left(-\frac{d}{2s^2}w+\frac f2+hq\right)X_A
=(-q'-hq+f)X_A.
$$

Consequently, for smooth radial tests,

$$
 CT(u)=E(u),\qquad CE(u)=T(L_j u),\qquad
 L_j=-\partial_\chi^2+\frac{J}{s^2}.
$$

The normalized radial eigenfunctions of $L_j$ are

$$
 v_{nj}=2^{j+1/2}j!\sqrt{\frac{n(n-j-1)!}{\pi(n+j)!}}\,
 s^{j+1} C_{n-j-1}^{j+1}(\cos\chi),\qquad n=j+1,j+2,\ldots .
$$

Here $C_m^\alpha$ is the Gegenbauer polynomial. Its equation gives $L_j v_{nj}=n^2 v_{nj}$. The change of variable $x=\cos\chi$ gives the weight $(1-x^2)^{j+1/2}$ in the polynomial inner product. Gegenbauer orthogonality and polynomial density give a full orthonormal basis in $L^2(d\chi)$.

The two tensor fields built from $v_{nj}$ satisfy the curl relations globally. Their pointwise norms near either pole are $O(s^{j-1})$ for $T$ and $O(s^{j-2})$ for $E$. Surface terms in the first-order curl equations therefore vanish as the excised polar spheres shrink. The equations hold distributionally and elliptic regularity for $3-\Delta$ makes both tensors smooth. Both have rough Laplacian eigenvalue $-\Delta=n^2-3=\ell(\ell+2)-2$, with $\ell=n-1$. At fixed $\ell$ the count is $2\sum_{j=2}^{\ell}(2j+1)=2(\ell-1)(\ell+3)$, in agreement with the [prior tensor conventions](../HDBLAST_TENSOR_ECHO_20261212/equations.md).

## Norms and concentration

For $u_n=\int_0^\pi \bar v_{nj}u\,d\chi$ and $A_j=2J/d$, direct integration gives

$$
\begin{aligned}
\|T(u)\|^2
 &=A_j\int_0^\pi\left(|u'+hu|^2+\frac d{s^2}|u|^2\right)d\chi\\
 &=A_j\int_0^\pi\left(|u'|^2+\left(\frac J{s^2}-1\right)|u|^2\right)d\chi
 =A_j\sum_n(n^2-1)|u_n|^2,\\
\|E(u)\|^2
 &=\langle T(u),T(L_j u)\rangle
 =A_j\sum_n n^2(n^2-1)|u_n|^2 .
\end{aligned}
$$

The curl inner product on the last line is first taken for smooth compactly supported tests. The sums for both norms follow by integration by parts and scalar Parseval on these tests, then by density and continuity on the respective Sobolev spaces. Pairing with each $T(v_{nj})$ or $E(v_{nj})$ gives the same diagonal factors by parts. The norm identities imply that the tensor expansions exhaust the entire norm. No extra radial solutions or polarizations remain.

Let $F_o(u)$ and $F_e(u)$ denote the fractions of the respective squared norms in an order set with $n=\ell+1\le N$. In a fixed sector take any nonzero even potential and put $p_n=|u_n|^2/\sum_k|u_k|^2$. Its odd potential with the same $u$ is admissible. The even numerator is at most $N^2$ times the odd numerator after the common normalization. The denominator ratio obeys

$$
\frac{\sum_n n^2(n^2-1)p_n}{\sum_n(n^2-1)p_n}
=\mathbb E_p[n^2]+\frac{\operatorname{Var}_p(n^2)}{\mathbb E_p[n^2]-1}
\ge\frac{\int_0^a(|u'|^2+J|u|^2/s^2)d\chi}{\int_0^a|u|^2d\chi}
\ge\frac{\pi^2+J}{a^2}.
$$

The first bound retains the mean exactly. The second uses the Dirichlet Poincaré inequality and $s\le\chi\le a$. Thus

$$
 F_e(u)\le \frac{(Na)^2}{\pi^2+j(j+1)}F_o(u).
$$

For $a=0.00146$ and $N=1049$ this factor is at most $0.1478055$. The full fraction is a weighted average over orthogonal sectors, with weights proportional to their total squared norms. The largest possible concentration therefore comes from the odd problem for this cap and band. Smooth fields supported strictly inside the cap have the same supremum as the weak class by density. This argument assumes that the tensor itself is TT and supported in the cap. Projecting a general localized stress onto TT can produce a spatial tail outside the cap.

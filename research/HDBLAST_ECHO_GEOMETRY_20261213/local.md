# How much earlier can a short bulk null ray arrive?

A null ray can leave the shell, stay on the retained side and reach a nearby comoving observer before light confined to the shell. The sign of the normal curvature selects the side. Its square sets the leading time difference. This local result requires a regular bulk embedding of the receiving shell.

## 1. Clocks and junction convention

Take signature $(-++++)$ and unit light speed. Along a great circle the induced metric is $-dt^2+a(t)^2 dx^2$, with $t$ comoving proper time and $x$ angle on the unit sphere. Emit at $P=(t_e,0)$ and place the comoving receiver at $x=\ell>0$. Put $a_e=a(t_e)$, $H=\dot a/a$ and $L=a_e\ell$. Thus $L$ is the arc length **at emission**. The arrival times $t_\Sigma$ and $t_{\rm b}$ refer to the same receiver clock. The shell light ray obeys
$$
 \ell=\int_{t_e}^{t_\Sigma}\frac{dt}{a(t)} .
$$
Let $U=\partial_t$, $k=U+a^{-1}\partial_x$ and $n$ be the spacelike unit normal into the chosen bulk gap. Then $-U\cdot k=1$. Use
$$
 K(X,Y)=g(\nabla_X n,Y),\qquad \kappa=K(k,k).
$$
We use one smooth bulk side up to the shell. Assume a regular timelike embedding, with an open collar on that side and no intervening boundary there. An auxiliary smooth extension across the shell can be used for local geometric calculations. It need not coincide with the reflected physical metric, whose normal derivative generally jumps.

For the physical specialization assume the [receiver junction and local Einstein embedding](gr.md) with reflection symmetry, unit AdS radius, $G_{MN}-6g_{MN}=\kappa_5^2 T_{MN}$ and tension $\sigma=6/\kappa_5^2$. Write the isotropic material density $e$ and pressure $p$ in units of tension. With $h$ the induced metric, normalized surface stress $\bar S_{ab}=S_{ab}/\sigma=(e+p)U_aU_b+(p-1)h_{ab}$ and trace $\bar S^a{}_a$, the one-sided Israel equation is
$$
 K_{ab}=-3\left(\bar S_{ab}-\tfrac13\bar S^c{}_c h_{ab}\right)
       =-3(e+p)U_aU_b-(1+e)h_{ab}.
$$
Consequently $\kappa=-3(e+p)$. Define $A=3a(e+p)$ and $B=1+e-H$. In spherical symmetry the bulk areal radius $r_{\rm bulk}$ satisfies $n(r_{\rm bulk})=-a(1+e)$ and $(U+n)(r_{\rm bulk})=-aB$ at the shell. Along the shell ray, the [advanced time](gr.md) satisfies $dv/dx=1/B$. The normal curvature involves $A$. The radial derivative encoded by $B$ alone cannot determine the advance.

In the [finite-channel model](../HDBLAST_FINITE_CHANNEL_20261213/enclosures.md) the corresponding isotropic effective combination is
$$
 3(e+p)=3u^2+4r_X+4\widetilde r-\widetilde{\mathcal T}.
$$
Here $u$ is the proper scalar velocity, $r_X$ the internal channel density and the tilded terms the signed density and trace of the [wave and charge sector](../HDBLAST_FINITE_CHANNEL_20261213/waves.md). The potential and tension drop out of this contraction. Applying the junction to this combination assumes that the averaged stresses actually admit such a local isotropic embedding. The [post-input construction](gr.md) supplies one such embedding under its exact constraint and branch assumptions. A small residual in the homogeneous constraint alone is insufficient. If the local surface stress is anisotropic, the actual null contraction $-3\bar S_{ab}k^ak^b$ is required.

## 2. Local arrival theorem

**Suppose $\kappa_e<0$.** For all sufficiently small positive $\ell$ there is a future bulk null geodesic from $P$ to the receiver. Its open segment lies strictly inside the retained side. In a sufficiently small convex normal neighborhood it gives the first causal arrival there. The advance is
$$
 \boxed{\displaystyle
 \lim_{\ell\downarrow0}\frac{t_\Sigma-t_{\rm b}}{L^3}
 =\frac{\kappa_e^2}{24},\qquad
 \lim_{\ell\downarrow0}\frac{t_\Sigma-t_{\rm b}}{a_e\ell^3}
 =\frac{A_e^2}{24}.}
$$
The second equality uses the junction. The geometric result needs no bulk stationarity, vacuum assumption or division by $H$. It applies at a smooth turn if a regular solution continues through it. For an emission near the end of a constructed interval, the neighborhood of the whole short trip must be covered.

### The squared interval to the shell light front

Let $\Omega$ denote Synge's world function on the auxiliary extension. For a geodesic $b$ affinely parametrized on $0\le q\le1$, twice the world function of its endpoints is the signed energy
$$
 \mathcal E(b)=\int_0^1 g_b(b',b')\,dq .
$$
Parametrize the shell light ray $c(y)$ by $y=a_e x$ and let $c_L(q)=c(Lq)$. At $P$, $c_y=k$. Along the ray $c_y=(a/a_e)k$. Its ambient acceleration $W=\nabla_{c_y}c_y$ has intrinsic part parallel to $c_y$, since the parameter need not be affine. The normal part is $-K(c_y,c_y)n$ by the sign convention above. Thus
$$
 W^2=(a/a_e)^4\kappa^2,\qquad W(0)^2=\kappa_e^2 .
$$

Join the endpoints of $c_L$ by the local ambient geodesic $b_L$. In a fixed coordinate chart write $\delta=c_L-b_L$. Both velocities are $Lk+O(L^2)$ uniformly in $q$. Subtract their coordinate acceleration equations. The two Christoffel terms agree to leading order, so
$$
 \delta''=L^2 W(0)+o(L^2),\qquad
 \delta'=L^2(q-\tfrac12)W(0)+o(L^2)
$$
uniformly, using zero endpoint differences. In particular $\delta=O(L^2)$. The first variation of $\mathcal E$ at $b_L$ vanishes for this fixed-endpoint variation. In the quadratic remainder replacing the metric by $g_P$ in the velocity square costs $O(L^5)$. The terms with one factor each of $\delta,\delta',b_L'$ are also $O(L^5)$ and those with two factors each of $\delta,b_L'$ are $O(L^6)$. Therefore
$$
 \begin{aligned}
 0-2\Omega(P,c(L))
 &=\mathcal E(c_L)-\mathcal E(b_L)\\
 &=\int_0^1 g_P(\delta',\delta')\,dq+o(L^4)
 =\frac{\kappa_e^2 L^4}{12}+o(L^4).
 \end{aligned}
$$
The shell light front thus reaches a point timelike separated from $P$ in the local extension. The chord to that event is timelike. We still have to find the **null** chord and check its side.

### Move the arrival along the receiver

Let $Q(t)$ be the receiver at time $t$ and $F(t)=2\Omega(P,Q(t))$. The endpoint variation of geodesic energy gives
$$
 F'(t)=2g(b'(1),U)=-2L+O(L^2)
$$
for the chord $b$ to $Q(t)$, uniformly within any fixed multiple of $L^3$ of $t_\Sigma$. Here $b'(1)=Lk+O(L^2)$ in the local chart. For fixed $d$,
$$
 F(t_\Sigma-dL^3)=L^4(2d-\kappa_e^2/12)+o(L^4).
$$
There is a unique zero in this window if its earlier edge has $d>\kappa_e^2/24$. The geodesic is future directed by its initial tangent. The zero gives the claimed coefficient. In the convex normal neighborhood no earlier local causal arrival is possible. Appending a timelike segment of the comoving receiver from that earlier arrival to the zero would make the zero chronologically related to $P$, contrary to its null separation.

### Check the retained side all the way to both endpoints

Let $y_\perp$ be a defining function for the shell, positive toward the retained side and with $\nabla y_\perp(P)=n$. Signed Gaussian normal distance is one choice. The tangential Hessian at $P$ equals $K$. Along the **null** chord $b$ just found, $b'=Lk+O(L^2)$ uniformly. Since $b$ is affine,
$$
 (y_\perp\circ b)''=(\nabla^2 y_\perp)(b',b')
 =L^2\big(\kappa_e+o(1)\big)
$$
uniformly. Both endpoint values vanish. Comparison with parabolas of second derivatives $L^2(\kappa_e\pm\varepsilon)$ gives
$$
 y_\perp(b(q))=\frac{L^2}{2}q(1-q)\big(-\kappa_e+o(1)\big)
$$
with uniform error **inside the parentheses**. This excludes a hidden crossing near either endpoint. Inward and outward endpoint slopes are respectively $-\kappa_e L^2/2+o(L^2)$ and $\kappa_e L^2/2+o(L^2)$. The maximum normal depth is $-\kappa_e L^2/8+o(L^2)$.

If $\kappa_e>0$, the short chord constructed in the extension lies on the discarded side. If $\kappa_e=0$, the cubic term vanishes and the pointwise test does not decide the side. When $\kappa$ vanishes along an entire shell null segment, that segment is itself a bulk null geodesic up to reparametrization. Pure tension is one example.

The leading argument also works with a $C^2$ Lorentzian extension on the chosen side and a $C^2$ shell. The local geodesic equation then has $C^1$ coefficients, its endpoint map is locally invertible near zero velocity, and the acceleration comparison uses continuity only. The energy expansion uses bounded second derivatives of the metric. A $C^2$ local defining function normalized at $P$ suffices. At a jump or a join in prescribed data these regularity hypotheses must be checked separately.

## 3. The next term for smooth data

For smooth geometry the change of curvature along the ray also enters. Write $\dot\kappa$ for the derivative along the shell ray per unit $t$ with $k$ normalized at each point. In the homogeneous case this is the ordinary time derivative. Then
$$
 \boxed{\displaystyle
 t_\Sigma-t_{\rm b}
 =\frac{\kappa_e^2}{24}L^3
  +\frac{\kappa_e\dot\kappa_e+2H_e\kappa_e^2}{24}L^4+O(L^5).}
$$
Equivalently, with $A_x$ the **total** derivative along the shell light ray, $dt/dx=a$,
$$
 \frac{t_\Sigma-t_{\rm b}}{a_e}
 =\frac{A_e^2}{24}\ell^3
  +\frac{A_e\big((A_x)_e+\dot a_e A_e\big)}{24}\ell^4+O(\ell^5).
$$

To derive the extra coefficient, use the same fixed parameter $y=a_e x$ for all points on $c$. Write
$$
 2\Omega(c(y),c(y+h))=c_4(y)h^4+c_5(y)h^5+O(h^6).
$$
The energy proof gives $c_4=-W^2/12$ at every starting point. Symmetry of $\Omega$ under endpoint exchange, expanding first at $y+h$ with increment $-h$, gives $c_5=c_4'/2$. At emission $dt/dy=1$, so $(W^2)'_e=2\kappa_e\dot\kappa_e+4H_e\kappa_e^2$.

One must also check the receiver derivative to the next order. At $t_\Sigma$ the comparison above gives $b_L'(1)=L c_y(L)-L^2 W(0)/2+O(L^3)$ in coordinates. Along the ray $g(c_y,U)=-a/a_e$ and the intrinsic acceleration is $2(d\log a/dy)c_y$, so $g(W(0),U_e)=-2H_e$. Thus
$$
 F'(t_\Sigma)=2L(-1-H_e L)+2H_e L^2+O(L^3)
 =-2L+O(L^3).
$$
A bounded second derivative of $F$ makes the quadratic effect of the time shift $O(L^6)$ in the squared interval. Solving for the shift gives the stated quartic term.

## 4. Independent check with a moving shell in exact anti-de Sitter space

Take the unit-radius AdS metric with $f(r)=1+r^2$ and radial part $-f\,dT^2+dr^2/f$. On a general smooth trajectory $r=a(t)$ put $\beta=\sqrt{1+a^2+\dot a^2}$ and $\dot T=\beta/f(a)$. The inward unit normal has components $(-\dot a/f,-\beta)$ in $(T,r)$. Direct differentiation gives
$$
 K_{UU}=(\ddot a+a)/\beta,\qquad \kappa=K_{UU}-\beta/a .
$$
This check concerns the geometry of a moving shell. A vacuum bulk need not support the fluxes in the incident records.

In the flat space with two timelike directions the AdS hyperboloid is represented by
$$
 X(t,\omega)=(\sqrt{1+a^2}\cos T,\sqrt{1+a^2}\sin T,a\omega),\quad
 \omega\in S^3,\qquad X^2=-1 .
$$
Nearby points are null related precisely when their embedding displacement squares to zero. The straight null segment then stays on the hyperboloid. For elapsed proper time $w$ and fixed angular separation $\ell$, the negative squared displacement is
$$
 G(w,\ell)=-(\Delta X_{\rm co})^2-4a_e a(t_e+w)\sin^2(\ell/2),
$$
where the first difference follows a single comoving worldline. Its flat acceleration satisfies $\ddot X_{\rm co}=-K_{UU} n-X_{\rm co}$ and $\ddot X_{\rm co}^2=K_{UU}^2-1$. Expanding the displacement about the midpoint and using $\dot X_{\rm co}^2=-1$ gives
$$
 -(\Delta X_{\rm co})^2=w^2+\frac{w^4}{12}(K_{UU}^2-1)_{\rm mid}+O(w^6).
$$
At $w=t_\Sigma-t_e$, midpoint expansion of $\ell=\int dt/a$ and of the product of endpoint radii gives
$$
 4a_e a(t_\Sigma)\sin^2(\ell/2)
 =w^2+\frac{w^4}{12}(2\ddot a/a-H^2-a^{-2})_{\rm mid}+O(w^6).
$$
The difference is $G=w^4\kappa_{\rm mid}^2/12+O(w^6)$ by the formulas for $\beta,K_{UU}$. At fixed $\ell$, $G_w=2w-H_e w^2+O(w^3)=2L+O(L^3)$ there. Substituting $w=L+H_e L^2/2+O(L^3)$ and expanding $\kappa_{\rm mid}$ about emission reproduces both terms in Section 3. This check retains the motion and acceleration of the full shell during propagation.

## 5. What can be inferred?

The [local concavity argument of Ishihara](https://doi.org/10.1103/PhysRevLett.86.381) and the [cosmological horizon comparison of Caldwell and Langlois](https://arxiv.org/abs/gr-qc/0103070) are relevant precedents. The [earlier HDblast reach calculation](https://github.com/maldonado-research/HDblast/blob/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_BULK_CAUSAL_REACH_20261204/README.md) considered finite excursions in specified extensions. Here the coefficient is a local limit. No universal separation at which the truncated series is accurate follows from that limit. A different remote path might arrive earlier.

The relative advance $(t_\Sigma-t_{\rm b})/L$ goes to zero quadratically, with every path locally causal in its own metric. An observable arrival requires a source that couples to bulk propagation in the required direction, a field with the appropriate characteristics and boundary conditions, a nonzero response at the receiver and a timing comparison with a shell signal. The result gives no amplitude or emission lag. It identifies neither the internal line coordinate with a bulk direction nor a higher-dimensional origin of the incident records.

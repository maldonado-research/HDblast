# Following the first reply with curvature

[Study overview](README.md) · [Independent solver](curvature.py) · [Null transport](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) · [Receiver calculation](../HDBLAST_RECEIVER_TIDES_20261219/weyl.md)

To isolate the effect of the receiver, extend the source calculation once with no outer boundary. Then solve for the difference using the **actual** curvature at the receiver. This subtraction matters. The extended solution can already have a nonzero outgoing-null curvature contraction at the wall location. Assigning the whole wall value to the correction would count that contribution twice.

The calculation is linear at fixed scalar degree $\ell\ge2$. It uses the spherical clocks, unperturbed initial geometry, one outward dust stream and identical copies of the gap. A unit perturbation of the initial marker drive sets the normalization. The program solves for curvature without reading any perturbed metric arrays. It shares the physical model and background with the metric approach.

## One source time and two ray labels

Use $u$ for the outgoing label, equal to background proper time at the emitter of radius $e=1.8$. Each incoming ray is labeled by $v$, the background time when it reaches the emitter. On the gap side set
$$
 B(u)=\sqrt{1+e^2-\mu(u)/e^2},\qquad
 f(u,r)=1+r^2-\mu(u)/r^2,\qquad
 R_u\big|_v=-f(u,R)/(2B),\qquad R(v,v)=e .
$$
The separation $\mathcal J=R_v$ satisfies $\partial_u\mathcal J=-f_r\mathcal J/(2B)$ and $\mathcal J(v,v)=B(v)/2$. The null derivatives are $k=(B/\mathcal J)\partial_v$ and $l=2\partial_u|_v$ with $k\cdot l=-2$.

Write $a_{\rm w}(s)$ for the background radius of the absorbing wall at intersection with outgoing label $s$. For an incoming ray that has met the wall, solve
$$
 R(s(v),v)=a_{\rm w}(s(v)),\qquad
 \frac{ds}{dv}
 =\left.\frac{\mathcal J}{a_{\rm w}'(s)+f/(2B)}\right|_{u=s(v)}>0 .
$$
This is a single crossing since $R$ decreases and the wall expands. There are two relevant times in the [background calculation](../HDBLAST_CAUSAL_REPLY_20261218/README.md). The first reply reaches the source at $u_*=0.50490940702548449\ldots$. The outgoing label approached at infinite receiver radius is $U=0.78910003014914645\ldots$. The wall segment needed for all emitter events through $U$ has labels
$$
 0=s(u_*)\le s(v)\le s(U)\simeq0.09857769480605 .
$$
At $v=0.65$, $s\simeq0.04943168909845$. These intersections lie in the earlier receiver solution through radius 6, when the emitter has received no reply. The upper endpoint $U$ is an emitter time. No signal sent at that endpoint is assumed to arrive at finite receiver time.

## Prescribe the difference at the wall

Let $w$ denote the trace-free coefficient of $R_{kikj}$ multiplying $(D_iD_jY)^{\rm TF}$ on the radius-$R$ sphere. Write $w_0(u,v)$ for the extension of the [earlier two triangles](../HDBLAST_UNEVEN_LAUNCH_20261219/curvature.py) to $0\le u\le v\le U$. Its incoming data are zero on the outgoing launch front $u=0$. Up to $v=u_*$ this gives the physical history. Beyond that it defines a comparison, obtained by continuing the gap equations through the receiver location without imposing the moving-wall junction. Only a finite patch is needed.

The solution of [the perfect-fluid wall](../HDBLAST_RECEIVER_TIDES_20261219/weyl.py) or [the quadrupole gas](../HDBLAST_RECEIVER_TIDES_20261219/gas.py) supplies $w_{\rm w}(s)$ with the source affine normalization. In those programs this variable is called `Wgap`. The wall-frame amplitude must be multiplied by the squared frequency ratio to give $w_{\rm w}$. The two backgrounds are identical. A first-order shift of the point of evaluation or boost of the null frame multiplies a vanishing background trace-free field.

On $u_*\le v\le U$ impose
$$
 \Delta w(s(v),v)=w_{\rm w}(s(v))-w_0(s(v),v).
$$
The [regular reflection calculation](../HDBLAST_RECEIVER_TIDES_20261219/reflection.md) gives zero difference at the corner, with a nonzero derivative into the region of the reply. Neither a second stream of matter nor a delta-function source is inserted on the returning ray.

## Two consecutive integrations

First solve on $s(v)\le u\le u_*$, $u_*\le v\le U$. The other three gap fields have zero differences on $v=u_*$. Use $\sigma$ for optical shear, $V$ for the coefficient of $R_{lkki}$ on $D_iY$ and $y$ for the mixed null trace-free coefficient. The [Bianchi equations](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) are linear, so the same transport law applies to each difference. Define
$$
 b=B/R,\quad b_l=-f/(BR),\quad \eta=(2B'+f_r)/B,\quad
 m=\mu/R^4,\quad L=\ell(\ell+2),\quad
 \mathcal I h(u,v)=\int_{u_*}^{v}\frac{\mathcal J(u,v')}{B(u)}h(u,v')\,dv'.
$$
The radial integrating factors and the incoming evolution give
$$
 \begin{aligned}
 \Delta\sigma&=-\mathcal I\Delta w,\\
 R^4\Delta V&=\tfrac43(L-3)\mathcal I(R^2\Delta w),\\
 \sqrt R\,\Delta y&=\mathcal I\!\left[\sqrt R
     \left(\Delta V/4-b_l\Delta w/2-2m\Delta\sigma\right)\right],\\
 \partial_u\Delta w\big|_v
   &=(\eta+b_l/4)\Delta w-\tfrac34 b\Delta y
              -\tfrac38\Delta V+3m\Delta\sigma .
 \end{aligned}
$$
The last equation integrates from $s(v)$ to $u$. The integration ranges stay inside the domain since $s$ increases with $v$. The result needed next is the full function $\Delta w(u_*,v)$.

Then solve on $u_*\le u\le v\le U$. The gap has this new incoming datum instead of a zero datum. The core has **zero initial differences** on its new inward characteristic, and all surface differences initially vanish, including the marker drive. The base solution still carries its earlier core waves and marker response. Use the [two-sided transport and jumps](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) and the [surface equations](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md) at absolute time $u$. Thus the background density continues to discharge. No coefficients are reset to their launch values. The core can accept a new wave and scatter part of it back. A center reflection is outside these triangles.

For a fixed harmonic and smooth coefficients these integrations give unique continuous answers within the curvature system. In the first region every integral is bounded in the supremum norm weighted by $\exp[-\gamma(u+v)]$ by its coefficient bound divided by $\gamma$. The radial powers of $R$ are bounded above and away from zero. On the second region the triangular boundary argument applies with shifted time origin and supplied incoming data. The instantaneous junction map copies the incoming and material data to the outgoing fields and squares to zero. All remaining terms contain an integration. This gives a contraction for sufficiently large $\gamma$, which here is only a norm parameter. This argument concerns the necessary curvature system and does not prove a spacetime reconstruction or control an infinite sum over angular modes.

## Measuring emission on the same clock

The [emitter lapse](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) in comoving coordinates is $1-qY/2$. Put $j=g-8\Sigma$ so the unperturbed power per area is $J=\Sigma j$. For a harmonic of the perturbation define
$$
 C=-\tfrac12\int q\,du,\qquad
 \delta J=\Sigma[(j-8\Sigma)q+F],\qquad
 \delta J_{\rm proper}=\delta J-C(8\Sigma-j)J .
$$
The integral starts at launch for the comparison, and at $u_*$ for the correction. This subtracts $C\,dJ/du$ since the emission coordinate for a fixed proper time shifts by $-CY$. The area per comoving solid angle changes fractionally by $-\nu Y$, as the marker number is conserved and the background emitter has fixed area. The proper power coefficient per initial solid angle is therefore $e^3(\delta J_{\rm proper}-\nu J)$. Its angular average vanishes at first order for the harmonics considered.

## Checks

Run `python3 -I -B curvature.py` with NumPy and the sibling receiver study present. The program uses Legendre–Gauss–Lobatto interpolation, with the same smooth extension for quadrature as the earlier studies. In the first region, the lower limit $s(v)$ is implemented by subtracting the interpolated time primitive at each ray's crossing. Values extended outside the characteristic domains have no physical interpretation. The correction is advanced separately to avoid subtracting two nearly equal luminosity traces at the endpoint.

The script compares 23 and 31 nodes for the source and transport calculation, with 57 and 63 nodes respectively for the receiver. It tests the perfect-fluid cases $\ell=2,4$ and the quadrupole gas for $\Gamma=0,3,100$, all at unit source response rate. It checks the second-order equation for $\kappa$ and the independent core relation for $\partial_u(M-P)$, where $M,P$ are the [core Weyl variables](../HDBLAST_UNEVEN_LAUNCH_20261219/core.md).

The first incoming ray provides a separate derivative check. For unit initial drive, the earlier jump transported to the emitter predicts $\alpha=\partial_u\Delta w(u,u)|_{u_*^+}\simeq-0.025887391454$. Set $\lambda=L/e^2$ and $D=(L-3)/e^2$. The newly forced core has $\Delta M''=-\Delta P''=D\alpha/6$ by the quiet initial characteristic. Hence $\Delta K''=-\alpha/4$, where $K$ is the spatial trace-free curvature amplitude, and $\Delta E'''=\lambda D\alpha/6$. The material equations give $\Delta\theta^{(4)}=\Delta E'''$ and $\Delta q^{(5)}=-2\Delta\theta^{(4)}$. Both the clock shift and the marker drive enter later, so
$$
 \Delta(\delta J_{\rm proper})^{(5)}(u_*^+)
   =-\Sigma_*(j_*-8\Sigma_*)\,\lambda D\,\alpha/3 .
$$
For the perfect-fluid quadrupole this is about $0.00308619$. The numerical derivatives are one-sided derivatives of the interpolated difference. High derivatives are sensitive to roundoff. The grid comparisons and residuals are checks of numerical consistency, without a certified error enclosure.

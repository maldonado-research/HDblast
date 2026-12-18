# Can the shell distinguish scalar waves from particles?

[Overview](README.md) · [Bulk propagation](bulk.md) · [Exact local series](collar.py)

The shell can respond identically to two **different** nearby spacetimes. We match the current and normal pressure throughout an interval of wall proper time. A local curvature measurement off the wall can discriminate between the sources. The construction specifies what arrives at the wall, leaving open what a given central emitter would deliver.

## Matched incident and escaping power

Use the [symmetric junctions](timing.md) with $V$ fixed and wall radiation $R$. For one retained interior choose real analytic amplitudes $I(t),O(t)$ at the wall. Here these symbols are signed scalar amplitudes, unlike the integrated fluences in the timing proof. Compare

* a free minimally coupled radial massless scalar with $U\phi=I+O$ and $n\phi=O-I$,
* two radial collisionless null streams along $U+n$ and $U-n$ with wall-frame intensities $I^2,O^2$.

In both cases $\rho_{\rm bulk}=P_n=I^2+O^2$ and $J=I^2-O^2$. Tangential pressure **per direction** is $p_\perp=2IO$ for the scalar and zero for the streams. With the same initial wall and mass data the analytic ordinary differential equations give identical $a,H,R,\mu$. The metric induced on the wall and its extrinsic curvature coincide. For instance, constant $O=\eta I$ with $|\eta|<1$ is a passive partial reflector with a net transfer $2(1-\eta^2)I^2$ to the two-sided wall. This is an imposed effective boundary law. It assumes the wall can store the transfer with pressure $R/3$ and does not derive a material action or relaxation.

The one-sided five-dimensional Ricci scalar just inside the wall is
$$
 {\cal R}_5=-20-4T^A{}_A=-20-12p_\perp.
$$
Thus the scalar and the particles differ by $-24IO$, although all the above wall histories coincide. Changing the sign of the reflected scalar at fixed power reverses the curvature difference. This is a statement about the smooth bulk limit, excluding the distributional curvature of the wall.

**Even at perfect absorption.** Suppose $O$ vanishes throughout the boundary interval. Then all stress components agree on the wall. Extend $U$ off the wall by the normal coordinates below and define $O=(U\phi+n\phi)/2$ there. Writing $x=H+\sigma$, the wave equation gives
$$
 n(O)\big|_{\rm wall}=\tfrac32 x I,\qquad
 n({\cal R}_5)\big|_{\rm scalar}=-36x I^2,\qquad
 n({\cal R}_5)\big|_{\rm streams}=0 .
$$
With inward proper distance $d>0$ the scalar curvature is $-20+36xI^2 d+O(d^2)$. The zero-return boundary value therefore does not make the scalar a null stream on an open region. The [bulk proof](bulk.md) obtains the related obstruction on spacelike initial data. The two normal directions and the two sets of data are different.

## Local Einstein solutions, with a limitation on what is posed

It is important that these matches satisfy the bulk constraints. Work locally near a wall event with $a>0$ in Gaussian normal coordinates, $y=0$ at the wall, $y<0$ inside. Put
$$
 ds^2=dy^2-L(t,y)^2dt^2+r(t,y)^2d\Omega_3^2,\quad
 U=L^{-1}\partial_t,\quad n=\partial_y,\quad
 K=L_y/L,\quad X=r_y,\quad Y=U(r),\quad F=X^2-Y^2.
$$
Boundary values are $L=1$, $L_y=1-2\rho-3p$, $r=a$, $r_y=a\sigma$. On the boundary the two normal constraints read
$$
 -3[U(Y)-KX]/r-3(1-F)/r^2=6+6P_n,\qquad
 -3[U(X)-KY]/r=-6J .
$$
The first follows from normal acceleration and the second from $\dot\sigma=2J-3H(\rho+p)$ and $\sigma-K=3(\rho+p)$. Off the wall solve the time-time and angular equations in normal form, with $\Box_h r=r_{yy}-U(Y)+KX$,
$$
 r_{yy}=r[2-2\rho_{\rm bulk}+(1-F)/r^2],\qquad
 L_{yy}=L[6+6p_\perp-2\Box_h r/r+(1-F)/r^2].
$$
For the scalar write $f=U\phi$, $w=\phi_y$. Its normal system is
$$
 f_y=U(w)-Kf,\qquad w_y=U(f)+3Yf/r-(K+3X/r)w .
$$
The first equation ensures local integrability as a gradient. Substituting $f=I,w=-I$ on the whole wall interval gives the normal derivative stated above. For the particles, separate conservation along the two null directions gives
$$
 \partial_y d_\pm=\mp U(d_\pm)-[2K+3(X\pm Y)/r]d_\pm,\quad
 d_+(t,0)=I^2,\quad d_-(t,0)=O^2.
$$
Transport with a real multiplicative coefficient preserves nonnegativity locally.

These are noncharacteristic **analytic** equations in the normal direction. To put them in first order form add $r_t,L_t,r_y,L_y$ and use commutation of partial derivatives. Only tangential first derivatives of the enlarged unknowns appear on the right. The Cauchy–Kowalevski theorem gives local analytic solutions. For the residual $E=G-6g-6T$, conservation and the contracted Bianchi identity reduce to
$$
 \partial_y(Lr^3 E_{yt})=0,\qquad
 \partial_y(Lr^3 E_{yy})=\partial_t(r^3 E_{yt}/L)
$$
when the time-time and angular equations hold. Both constraints thus vanish throughout the local solution. The matching interior on the other side is identical.

Gluing identical scalar copies with nonzero normal derivative requires a surface scalar source. With a continuous even extension $\phi(t,y)=\phi(t,-y)$ across the wall, the coefficient of $\delta(y)$ in $\Box_g\phi$ is $-2w$ in the left interior convention. Its product with $f$ is $2J$, consistent with the assumed energy balance. This flux condition allows an effective dissipative boundary, without specifying its microscopic degrees of freedom. For positivity of mass in a small open interior take strictly positive mass on the wall. At $\mu=0$ with nonzero incident energy in an untrapped region, $n(\mu)=4a^4(\sigma\rho_{\rm bulk}+HJ)>0$ would otherwise force negative mass just inside. The limiting mass-free state of a completed pulse can have zero incident power.

This is an existence argument near each event. Timelike analytic data do not imply a stable evolution from noisy measurements. The two local solutions need not arise from the same spacelike initial data, admit a regular center or have the same incoming profile far away. A nonzero real analytic pulse cannot have compact support in time. In particular the exact smooth profile in the [Vaidya check](vaidya.md) is a separate construction. Interior measurements of curvature are hypothetical. There is no proposed measurement of an accessible extra dimension here.

## Check and prior work

Run **python3 -I -B collar.py**. It computes bivariate Taylor coefficients with exact fractions for three boundary laws. It checks the Einstein constraints through second total degree off the boundary, reconstructs curvature independently from the metric, and compares the normal slopes. This finite check is separate from the existence proof.

The incompatibility of Vaidya radiation with an exact null-gradient scalar is established in [Faraoni, Giusti and Fahim, 2021](https://doi.org/10.1140/epjc/s10052-021-09040-9). Here the question is narrower. Can a scalar and particle beams agree exactly on a moving gravitating wall, and which local curvature data distinguish their extensions?

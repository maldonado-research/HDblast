# A compact tensor source and the onset of its signal

The experiment uses a fixed angular cap on a round shell. Two scalar fields suffice to compute the two observed tensor components. The choice of cap matters. For this profile the leading tensor response at the edge grows like **lag to the power 16.5**, compared with 2.5 for an ideal point. Its leading polarization ratio samples the ray from the nearest edge.

## 1. Angular profile and physical stress

Let $s$ denote angular distance from the cap center $o$, $p=12$, and $\rho=0.4/47$ radians. On the unit three-sphere set

$$
 B_\rho(s)=N_\rho\frac{s}{\sin s}\left(1-\frac{s^2}{\rho^2}\right)_+^p,\quad
 4\pi\int_0^\rho B_\rho(s)\sin^2s\,ds=1 .
$$

Use the limiting value at zero and set the function to zero beyond the cap. The profile is $C^{11}$ across its edge. Its physical radius along the shell is $a(\tau)\rho$. For degree $\ell$ let $n=\ell+1$. The scalar zonal addition kernel is $n\sin(ns)/(2\pi^2\sin s)$. Orthogonality gives the multiplier

$$
 w_n=\frac{4\pi}{n}\int_0^\rho B_\rho(s)\sin s\sin(ns)\,ds
     =\frac{A_p(n\rho)}{A_p(\rho)},\qquad
 N_\rho=\frac{1}{4\pi\rho^3 A_p(\rho)},\qquad
 A_p(z)=2^p p!\,\frac{j_{p+1}(z)}{z^{p+1}} .
$$

Here $j_k$ is a spherical Bessel function. Integrate the cosine series termwise using the beta integral to obtain $\int_0^1(1-t^2)^p\cos(zt)\,dt=2^p p!\,j_p(z)/z^p$. Negating its derivative gives $\int_0^1 t(1-t^2)^p\sin(zt)\,dt=z A_p(z)$. In particular $w_1=1$ and $|w_n|\le1$ since $|\sin(ns)|\le n\sin s$. The subscript on $w_n$ is the shifted degree.

### Why this scalar profile represents a compact tensor drive

A tensor polarization at one point needs a prescription for extending it over a cap. The following construction gives the required harmonic weights and preserves support. Use the conventions of the [tensor reduction](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md). Let $P_+$ be the unit plus tensor at $o$, $\delta_\Omega$ the unit-sphere delta, and $L=-\widehat\nabla^2+3$ the positive rough Laplacian plus three on symmetric tensors on the unit sphere. Define

$$
 \mathcal W_\rho=
 4\pi\int_0^\rho B_\rho(s)\sin s\,
        \frac{\sin(s\sqrt L)}{\sqrt L}\,ds,\qquad
 S_\rho(\tau)=a(\tau)^{-3}\mathcal W_\rho(P_+\delta_\Omega).
$$

The sine propagator solves $v_{ss}+Lv=0$ with zero displacement and the specified initial velocity. Its speed in the auxiliary variable $s$ is one. Indeed the derivative of the local energy $(|v_s|^2+|\widehat\nabla v|^2+3|v|^2)/2$ is the divergence of the flux $\langle v_s,\widehat\nabla v\rangle$. The normal flux is bounded by the energy density. The energy in a geodesic ball shrinking with unit speed therefore cannot increase. Approximate the initial point by smooth data in successively smaller balls to obtain the same support statement distributionally. Integrating to $\rho$ confines the seed to the cap. This construction specifies an externally prepared angular pattern. The variable $s$ labels angular distance.

In physical orthonormal components, prescribe the mixed angular stress

$$
 \Pi_\rho=Q_s\left(f_6 C S_\rho+f_7 K C S_\rho\right),\qquad
 f_m(\tau)=W(\tau)\tau_+^m/m!,
$$

where $W$ is the [common temporal cutoff](README.md), equal to one near onset. The operator $C$ is the linearized Cotton–York tensor on each physical round slice, and $K$ the symmetrized spatial curl. Both are local. As in the [point construction](../HDBLAST_FIRST_SIGNAL_20261214/signal.md), the output is transverse and trace free (TT). The amplitude $Q_s$ is common. This stress is compatible with the angular conservation law at linear order. Its material generation remains open.

The self-adjoint operator $\mathcal W_\rho$ acts on each TT harmonic as $w_n$ because $LT=n^2T$. On that harmonic $K$ has eigenvalue $\sigma n/a$, $\sigma=\pm1$, and $C=K(K^2-a^{-2})/2$. Testing the stress against a unit-sphere orthonormal harmonic $T$ therefore gives

$$
 Q_s\, w_n \frac{n(n^2-1)}{2a^6}
     \left(\sigma f_6+\frac{n}{a}f_7\right)
     \big(T^\ast(o):P_+\big).
$$

The factor $a^{-3}$ in the seed converts unit angular volume to proper spatial volume. The stress has the same degree weights in both curl sectors. An arbitrary choice of parallel-transported polarization times a scalar envelope need not have this property.

The seed is also regular at fixed width. For any spectral frequency $\nu=\sqrt{\lambda}$ of $L$ the multiplier is $A_p(\nu\rho)/A_p(\rho)=O(\nu^{-14})$ by the same integral and the fixed-order Bessel asymptotic. Thus $\mathcal W_\rho$ gains fourteen spatial Sobolev orders by ellipticity. A point seed belongs to $H^{-2}$ in three dimensions. After filtering and at most four spatial derivatives, the stress belongs to $H^8$, hence to $C^6$ in angle.

## 2. Scalar evolution and tensor readout

Let $F_m$ be the scalar bulk solution with inward normal derivative $-3(f_m/a^m)B_\rho$ at the shell. The harmonic test above and the [angular identities](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md) show that these drives have precisely the required multipliers. Use the [null coordinates and rescaling](../HDBLAST_ANGULAR_RESOLUTION_20261214/waves.md), with $t=(x+z)/2$, $y=(z-x)/2$ and angular coordinate $\chi$. On the shell $d\tau=a\,dt$. Set

$$
 \psi_m=r^{3/2}\sin\chi\,F_m,\qquad
 J=\frac{\Omega^2}{r^2},\qquad
 V=\Omega^2\left(\frac{15}{4}-\frac{1}{4r^2}+\frac{9M}{4r^4}\right).
$$

The identity $\sin\chi\,\widehat\Delta F=(\partial_\chi^2+1)(\sin\chi\,F)$ gives

$$
 \partial_t^2\psi_m-\partial_y^2\psi_m-J\partial_\chi^2\psi_m+V\psi_m=0,\qquad
 -\partial_y\psi_m\big|_{y=0}
 =3a^{5/2-m} f_m\sin\chi\,B_\rho(\chi)+c\,\psi_m,\quad c=\tfrac32 a(1+e).
$$

Here $e$ is shell matter density in tension units. No further spatial volume factor belongs in this boundary condition. Every angular derivative solves the same equation, with the corresponding derivative of $\sin\chi\,B_\rho$. Near the origin this profile extends as the odd polynomial $N_\rho\chi(1-\chi^2/\rho^2)^p$.

At the receiver put $D_\chi=\partial_\chi$ and $b_c=\cot\chi$. The angular identities give

$$
\begin{aligned}
 H_+&=\frac{Q_s}{2}\left[D_\chi^4+2b_cD_\chi^3-(3b_c^2+2)D_\chi^2+b_c(3b_c^2+5)D_\chi\right]F_7,\\
 H_\times&=\frac{Q_s}{2}\left[-D_\chi^3-b_cD_\chi^2+(b_c^2-1)D_\chi\right]F_6.
\end{aligned}
$$

In terms of the derivative fields $d_j^{(m)}=\partial_\chi^j\psi_m(t,0,\chi)$ this becomes

$$
 \begin{aligned}
 H_+&=\frac{Q_s}{2a^{3/2}\sin\chi}\Big[
 d_4^{(7)}-2b_c d_3^{(7)}+(3b_c^2+4)d_2^{(7)}
 -(3b_c^3+5b_c)d_1^{(7)}+3(1+b_c^2)^2d_0^{(7)}
 \Big],\\
 H_\times&=\frac{Q_s}{2a^{3/2}\sin\chi}\Big[
 -d_3^{(6)}+2b_c d_2^{(6)}-(3b_c^2+4)d_1^{(6)}
 +(3b_c^3+5b_c)d_0^{(6)}
 \Big].
 \end{aligned}
$$

To check, substitute $F_m=\psi_m/(a^{3/2}\sin\chi)$ into the plus and cross operators at fixed time. Each angular derivative on the quotient acts on its numerator as $\partial_\chi-\cot\chi$, retaining derivatives of the cotangent. The formulas apply away from either pole. Terms can nearly cancel, so component errors need independent checks.

## 3. A high-degree tail estimate

Consider a single radial harmonic response $v=r^{3/2}H_n$ to the scalar coefficient $f_m/a^m$, before inserting the angular weight. On a smooth regular triangle $0\le y\le t\le T$ with $v(t,t)=0$, it satisfies

$$
 v_{tt}-v_{yy}+q_n v=0,\quad q_n=n^2J+V,\qquad
 -v_y(t,0)=f(t)+c(t)v(t,0),\quad f(t)=3a^{5/2-m} f_m(\tau(t)).
$$

For bounds on a shell segment the auxiliary triangle must be covered by the coefficients. If the metric is given only for $z=t+y\le T$, extend the coefficients smoothly with bounded derivatives and strictly positive $J$ outside that boundary, keeping the prescribed values inside. The shell up to $T$ is independent of this extension by radial finite propagation.

Take $q_n\ge\kappa_n^2$ with $\kappa_n>c_{\max}=\|c\|_\infty$. Define

$$
 E_0=\tfrac12\int_0^t(v_t^2+v_y^2+q_n v^2)\,dy,\qquad E=E_0-\tfrac12 c\,v(t,0)^2.
$$

Since $v(t,t)=0$, integrating $\partial_y(v^2)$ gives $|v(t,0)|^2\le 2E_0/\kappa_n\le 2E/(\kappa_n-c_{\max})$. Differentiation cancels the upper endpoint flux because $v_t+v_y=0$ there. Hence

$$
 E'\le L_n E+f(t)v_t(t,0),\qquad
 L_n=\frac{\|\partial_t\log q_n\|_\infty+\|c'\|_\infty/\kappa_n}
 {1-c_{\max}/\kappa_n}.
$$

Integrate by parts in the source term for quiet initial data. With $M_0=\sup_{[0,T]}|v(t,0)|$ the accumulated work is at most $M_0(\|f\|_\infty+\|f'\|_1)$. Grönwall and the trace inequality imply

$$
 M_0\le \frac{2e^{L_nT}}{\kappa_n-c_{\max}}
   \left(\|f\|_\infty+\|f'\|_1\right).
$$

On a fixed regular interval with $J$ bounded below by a positive constant and bounded first derivatives, $\kappa_n$ can grow linearly in $n$ and $L_n$ stays bounded for large $n$. Thus the scalar trace is uniformly $O(1/n)$ as long as the shell radius stays bounded away from zero. At fixed $\rho>0$, the Bessel formula gives $w_n=O(n^{-p-2})$. The angular projector factors $C_\ell,S_\ell$ have magnitude at most one by the positive binomial weights. Their plus and cross prefactors grow at most as $n^6$ and $n^5$. Consequently the omitted sums after degree $N$ are $O(N^{4-p})$ for plus and $O(N^{3-p})$ for cross, here $O(N^{-8})$ and $O(N^{-9})$. These are asymptotic bounds on the exact harmonic series, with constants depending on the profile and background. They do not quantify a numerical error at any particular cutoff.

### Every finite harmonic cutoff leaks at both receivers

The [point-source cutoff argument](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md) assumes algebraic weights. Here the weights contain Bessel functions, but the chosen angles admit a direct proof. Write $\alpha=m_0/235$ with $m_0=5$ or $25$, $\rho=2/235$ and $z=\exp(i/235)$. Consider the two sums

$$
 \sum_{\ell=2}^N w_n\,n p_n C_\ell(\alpha),\qquad
 \sum_{\ell=2}^N w_n\,p_n S_\ell(\alpha),\qquad
 p_n=(n^2-4)n(n^2-1).
$$

After multiplying by $A_p(\rho)$ both are Laurent polynomials in $z$ over the algebraic numbers. In fact $A_p(n\rho)$ has the powers $\pm2n$ with nonzero coefficients. To see this, write $j_k(x)$ in terms of $\sin x,\cos x$. The coefficient rows for $j_0,j_1$ are $(1/x,0)$ and $(1/x^2,-1/x)$. The recurrence $j_{k+1}=(2k+1)j_k/x-j_{k-1}$ preserves the nonzero determinant of consecutive rows. At $x=n\rho$ the row is real, rational and nonzero, so both exponential coefficients are present.

The largest power in each of $C_\ell,S_\ell$ is $m_0\ell$, from the first term of the [binomial sum](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md). No term of opposite frequency can cancel it because the signed frequencies before taking real and imaginary parts run from $\ell$ down to $4-\ell$. Thus $2(N+1)+m_0N$ occurs uniquely in each weighted sum. By Hermite–Lindemann, $z$ is transcendental, so neither sum vanishes for any finite $N\ge2$.

For the prescribed nonzero drive, the fixed-degree response begins with $3a(0)^{-m}\tau_+^{m+1}/(m+1)!$. The two sums therefore give nonzero initial coefficients of orders eight and seven, respectively, at both receivers. This proves immediate leakage in exact arithmetic for the degree truncation. The infinite sums vanish because they are proportional to the two spatial stress profiles outside the cap. By absolute convergence the finite sums are at most $O(N^{-7})$ and $O(N^{-8})$, respectively, using the same degree bounds without the radial factor. This analysis gives no lower bound on the size of the leakage.

## 4. The first signal from the edge of a fixed cap

The [causal bounds](cones.md) restrict when a signal can arrive. Here we compute the exact local onset before any angular truncation. Assume the [isolated, smooth, transverse first branch](../HDBLAST_FIRST_SIGNAL_20261214/signal.md) and its [differentiated retarded expansion](../HDBLAST_ANGULAR_RESOLUTION_20261214/correction.md), uniformly for neighboring ray endpoints. Require that the earliest arrival from the cap occurs on this branch from the nearest edge, with no competing ray or incoming signal. The calculation below uses the shell clock in **proper** units. Denote reception proper time by $t_f$.

Fix the center-to-receiver angle $\alpha$ with $\rho<\alpha$ and $\alpha+\rho<\pi$. Let $q=\alpha-\rho$ be the nearest angular distance. For the two receivers here, $q=0.6/47$ and $4.6/47$ radians. Write $F_m^0(t_f,\gamma)$ for the scalar trace with angular delta instead of $B_\rho$. Isotropy and linearity give the exact angular convolution

$$
 F_m(t_f,\alpha)=\frac{2\pi}{\sin\alpha}
 \int_q^{\alpha+\rho}\!\sin\gamma\,F_m^0(t_f,\gamma)
 \left[\int_{|\alpha-\gamma|}^{\rho}\sin s\,B_\rho(s)\,ds\right]d\gamma .
$$

Indeed in polar coordinates about the receiver the integration measure is $2\pi\sin^2\gamma\,d\gamma\,d\cos\beta$, with $\cos s=\cos\alpha\cos\gamma+\sin\alpha\sin\gamma\cos\beta$. Changing from $\cos\beta$ to $s$ gives the bracket, which equals

$$
 \frac{N_\rho\rho^2}{2(p+1)}
 \left[1-\frac{(\alpha-\gamma)^2}{\rho^2}\right]^{p+1}.
$$

### Leading coefficient

Use $g_j(u)=u_+^j/\Gamma(j+1)$. Let $u(t_f,\gamma)$ be the proper emission time of the direct ray landing at the specified event, measured from onset. Put $u=u(t_f,q)$, $a_*=a(0)$, and $P=-\partial_q u|_{t_f}=a(u)b>0$, where $b$ is the tangential launch fraction. The angular derivative identity follows from the [endpoint formula](../HDBLAST_FIRST_SIGNAL_20261214/geometry.md). The point kernel gives

$$
 F_m^0(t_f,\gamma)
 =a_*^{3-m}A(t_f,\gamma)\left[g_{m-1/2}(u(t_f,\gamma))+
 O(u(t_f,\gamma)_+^{m+1/2})\right],\qquad
 A=\frac{3}{\sqrt2\,\pi^{3/2}\sqrt{\mathcal A}} .
$$

Here $\mathcal A$ is the physical screen volume per launch solid angle, and $A$ includes the per-face junction factor three. In the point convolution the angular delta is normalized against unit angular measure, so proper source volume supplies $a^3$.

With $d=p+2$ and $x=\gamma-q$, the bracket is proportional to $x^{d-1}(1-x/(2\rho))^{d-1}$. Only $x=O(u)$ contributes as $u\downarrow0$. Set $v=u-u(t_f,q+x)=Px+O(x^2)$. The leading integral uses

$$
 \int_0^u v^{d-1}g_{m-1/2}(u-v)\,dv=\Gamma(d)\,g_{m+d-1/2}(u).
$$

Thus the leading scalar term is $a_*^{3-m}A(t_f,q)\mathcal W\,g_{m+d-1/2}(u)$ with

$$
 \mathcal W=
 2^{p+1}\pi N_\rho p!\,\rho^{1-p}\,
 \frac{\sin q}{\sin\alpha\,P^d}.
$$

Apply the angular operators at fixed $t_f$. The leading derivative orders on $F_6,F_7$ are $-\partial_\alpha^3$ and $\partial_\alpha^4$ respectively. Each derivative of the time argument supplies $-P$. With the following coefficient evaluated at the first landing,

$$
 \boxed{
 (H_\times,H_+)=
 \frac{3Q_s\,\mathcal W}{2\sqrt2\,\pi^{3/2}\sqrt{\mathcal A}}\,
 (b^3,b^4)\,g_{d+5/2}(u)
 +O(u_+^{d+7/2}) .}
$$

For $p=12$ the leading temporal power is $33/2$. Both leading coefficients imply a nonzero signal just inside the cone when $Q_s\ne0$ under the stated assumptions. The ratio approaches $b$ for the ray spanning the angle $q$. Relative to a point at that angular distance with the same normalization, the cap introduces a factor $\mathcal W\Gamma(7/2)u^{14}/\Gamma(35/2)$ to leading order. The width is held fixed as $u$ decreases. This expansion is not uniform as $\rho\to0$ or incidence approaches tangency.

### Initial drift of the ratio

Let $H_*=\dot a(0)/a_*$ and let $D=\partial_\alpha|_{t_f}$, which acts as $\partial_q|_{t_f}$ on functions of the edge distance alone. In the point calculation the coefficient of $g_{m+1/2}$ inside the brackets is $B/A+(3-m)(m+1)H_*$, where $B/A$ is independent of $m$. The last summand comes from the factor $a(\tau)^{3-m}$ in the time convolution.

In the cap calculation the new coefficient of $g_{m+d+1/2}$ inside the leading scalar amplitude is

$$
 \frac BA+(3-m)(m+1)H_*+
 d\left[\frac{D\log A+\cot q-(d-1)/(2\rho)}{P}
       -\frac{(d+1)DP}{2P^2}\right].
$$

To see the last two terms, expand $\sin(q+x)A(t_f,q+x)(1-x/(2\rho))^{d-1}$ and use

$$
 x^{d-1}dx=\frac{v^{d-1}}{P^d}
 \left(1-\frac{(d+1)DP}{2P^2}v+O(v^2)\right)dv .
$$

Integrating one additional power of $v$ contributes the factor $d$. All the extra terms in the square brackets are common to the two components.

After factoring out the signs, the first two angular orders on $F_m$ are $D^k+c_k\cot\alpha\,D^{k-1}$ for $(m,k,c_k)=(7,4,2)$ and $(6,3,1)$. With $p_u=Du=-P$ the corresponding derivative terms add

$$
 k\,\frac{D\log(A\mathcal W)}{p_u}+
 \frac{k(k-1)}2\frac{Dp_u}{p_u^2}+
 \frac{c_k\cot\alpha}{p_u}
$$

to the normalized next coefficient. In the quotient $r=H_+/H_\times$, the unknown common coefficient and the spatial correction both cancel. The expansion of the source contributes $-32+21=-11$ times $H_*$. Since $g_{d+7/2}/g_{d+5/2}=2u/(7+2d)$,

$$
 r=\frac{P}{a_*}
 \left[1+\frac{2u}{7+2d}
 \left(-11H_*+
 \frac{D\log(A\mathcal W)+\cot\alpha}{p_u}
 +3\frac{Dp_u}{p_u^2}\right)+O(u^2)\right].
$$

The prefactor varies with $u$. Write $T$ for the meridional Jacobi field at landing. The screen identity gives $A\propto b^{3/2}/(a_f^{3/2}\sin q\sqrt T)$. Substituting $\mathcal W$ cancels the $\sin q$ dependence, while $D/p_u=\partial_u|_{t_f}$ on edge functions. In particular $Dp_u/p_u^2=H(u)+\partial_u\log b|_{t_f}$. Expanding $P/a_*=a(u)b(u,q)/a_*$ at fixed $q$ gives $r=b(0,q)[1+K_\rho u+O(u^2)]$ with

$$
 \boxed{(7+2d)K_\rho=
 (7+2d)\partial_u\log b|_q+
 (9-2d)\partial_u\log b|_{t_f}
 -9H_*-\partial_u\log T|_{t_f}.}
$$

All derivatives on the right are at onset. The two numerical multipliers $7+2d$ and $9-2d$ are $35$ and $-19$ here. An offset in receiver proper time differs from $u$ by the ray frequency shift at first order. Neither this slope nor the leading power gives a usable threshold or a bound on the error at an assigned nonzero delay.

### Check against a flat slab

There is an independent way to compute the slope in the [static plane control](../HDBLAST_FIRST_SIGNAL_20261214/finite.md). Take tangential distances $\alpha,q=\alpha-\rho$ and slab thickness $h>0$. Put $R(\gamma)=\sqrt{h^2+\gamma^2}$ and write $R=R(q)$, $b=q/R$. The Euclidean cap has density proportional to $(1-s^2/\rho^2)_+^p$. Its angular integral replaces $\sin\gamma,\sin\alpha$ by $\gamma,\alpha$ in the convolution. Differentiate the **cap weight** at fixed $\gamma$, leaving the point solution untouched. No endpoint terms arise through the fourth derivative since the weight vanishes to order $d-1$.

With $x=\gamma-q$, the flat operators to the orders needed are $D^k+(c_k/\alpha) D^{k-1}$ up to sign. Acting on $x^{d-1}(1-x/(2\rho))^{d-1}/\alpha$ gives a leading term proportional to $x^{j-1}$ with $j=d-k$. Its relative linear correction is

$$
 \left[-\frac{d(d-1)}{2\rho}+\frac{k-c_k}{\alpha}\right]\frac{x}{j} .
$$

The new integration variable is $v=R(q+x)-R$. The remaining amplitude is proportional to $G(\gamma)=\gamma R(\gamma)^{-3/2}$. Thus, apart from the common next point coefficient, the coefficient of $g_{d+7/2}$ relative to the leading coefficient is

$$
 \frac{-d(d-1)/(2\rho)+2/\alpha}{b}
 +\frac{jG'(q)}{bG(q)}-\frac{j(j+1)R''(q)}{2b^2},
$$

using $k-c_k=2$ for both polarizations. The difference between $j=d-4$ and $j=d-3$ gives the relative drift per unit proper lag

$$
 K_{\rm slab}=\frac{2}{7+2d}
 \left[-\frac{G'(q)}{bG(q)}+\frac{(d-3)R''(q)}{b^2}\right]
 =\frac{9-2d-(8-2d)/b^2}{(7+2d)R}.
$$

This agrees with the boxed drift law using $H_*=0$, $\partial_u\log b|_q=0$, $\partial_u\log b|_{t_f}=(1-1/b^2)/R$ and $T=q$ in the plane geometry. The check applies before the second image arrives.

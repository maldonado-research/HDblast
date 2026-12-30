# Clock intervals, energy and the angle swept by a returning ray

[Study](README.md) · [Earlier radial model](../HDBLAST_STREAMS_20261230/evolution.md)

**A clock interval and a particle energy shift give two ways of tracking the same return.** For radial light their factors coincide. For rays moving sideways as well, the difference measures how the angular displacement changes from ray to ray. The relation below is the first variation of a family of null geodesics. It works with a time-dependent gravitational field.

## One family at a time

Let $u$ be emitter proper age, extended into the gap by outgoing radial light. A particle departs the receiver on the cone labeled $v$ at receiver proper time $\tau(v)$ with $C(v)=d\tau/dv$. Give each ray unit local energy there. Write $x(u,v)$ for its radius and $\theta(u,v)$ for the total angle it has traveled along its great circle on the unit three-sphere, starting at zero. By spherical symmetry take the same starting point and oriented great circle for all members of the family. The physical ensemble can sample all tangential directions uniformly.

Put $D=x_v$, $p=-p_r=a p^u>0$, $K=-p_u$, $\ell=p_\theta\ge0$ and $q=\ell^2/(p^2 x^2)$. Angular momentum $\ell$ is constant on a ray and can vary with $v$. In the metric $ds^2=-a^2h\,du^2-2a\,du\,dr+r^2d\Omega_3^2$, the null condition and the ray equations imply

$$
 K=ap(h+q)/2,\qquad x_u=a(q-h)/2,\qquad
 \theta_u=a\ell/(p x^2),\qquad K+p x_u=\ell\theta_u .
$$

Let $X=(u,x,\theta)$ and $k$ be the affinely parametrized tangent with this momentum. Since $X_u=k/k^u$ and the variations commute,

$$
 \partial_u(k\cdot X_v)
 = k\cdot\nabla_v(k/k^u)=0 .
$$

Here $\nabla_u k=0$ along the ray and $k^2=0$ on the family. At departure $X_u+X_v$ is $C(v)$ times the receiver unit timelike velocity. Contract with $k$ using unit departure energy and $k\cdot X_u=0$. The result is

$$
 \boxed{pD-\ell\theta_v=C(v)} .
$$

This identity can be checked across adjacent labels at fixed $u$. Compare $\bar p\,\Delta x-\bar\ell\,\Delta\theta$ with $\bar C\,\Delta v$, where bars denote arithmetic endpoint means. This is a trapezoidal consistency check with local error of order $(\Delta v)^3$ for smooth data. A radial turning point $x_u=0$ does not by itself invalidate the identity.

## A test using two intervals

On a smooth branch of transverse hits at the emitter, write $v=v_*(u)$ with $v_*'>0$, $x(u,v_*)=s(u)$ and $\Theta(u)=\theta(u,v_*)$. The local energy ratio is $E_s=K+p s'$, with $s'=x_u+Dv_*'$. Hence

$$
 E_s=C(v_*)v_*'+\ell(v_*)\Theta'(u).
$$

Fix an inward normal speed $\mu$ at release in the receiver frame, $0<\mu\le1$. Then $\ell(v)=R(v)\sqrt{1-\mu^2}$. Choose two hits $u_1<u_2$ with paired departures $v_1,v_2$. Integrating eliminates both timing and angle derivatives,

$$
 \boxed{
 \mathcal D_{12}=
 \int_{u_1}^{u_2}\frac{E_s(u)}{R(v_*(u))}\,du
 -\int_{\tau(v_1)}^{\tau(v_2)}\frac{d\tau}{R}
 =\sqrt{1-\mu^2}\,[\Theta(u_2)-\Theta(u_1)] .
 }
$$

Both radii refer to the receiver at departure. The first integral requires an association of hits to departures throughout the interval. The second uses only the receiver clock and its radius history. These energy ratios compare individual tagged packets. Net power includes the crossing rate as well.

For a nonzero angle difference the quotient $\mathcal D_{12}/\Delta\Theta$ must lie in $[0,1)$ and give the same value on every interval of a fixed cone. A first interval can set the cone and a second can test it. If $\Delta\Theta=0$, then $\mathcal D_{12}$ must vanish and that interval alone cannot determine the speed. A constant angular displacement can therefore hide obliqueness in a timing test.

Suppose the measured integral difference and angular difference have absolute errors bounded by $e_D$ and $e_\theta$ respectively. Each interval requires a candidate $c=\sqrt{1-\mu^2}$ to satisfy

$$
 |\mathcal D_{\rm measured}-c\,\Delta\Theta_{\rm measured}|\le e_D+c e_\theta.
$$

An empty intersection of the admissible sets excludes a common cone under those error bounds. For variable $\mu$, the right side of the exact integral identity becomes $\int\sqrt{1-\mu(v_*)^2}\,d\Theta$. Dividing by the endpoint angle difference need no longer give a physical speed.

## What the test assumes

The angular difference describes variation in the **sweep of successive rays**. It is distinct from the opening angle at departure. Tracking it requires directional labels and a continuous choice of winding if the path wraps. For an unresolved mixture of paths, a total flux and an average energy generally do not supply these data. A turning ray may miss the emitter. At folds one must separate the branches before using the hit formula. Collisions, new production in transit or loss of packet identification also change the inference. The clock relation is a conditional consistency test for this model. No measured cosmological return signal or finite instrumental precision is assumed.

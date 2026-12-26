# How narrow can a thermal replacement be?

[Overview](README.md) · [Exact arithmetic](width.py) · [Thermal port measure](../HDBLAST_JOINT_EMISSION_20261219/cone.md) · [Multistream equations](geometry.md)

A cone of zero angular thickness is singular. Could one broaden it and preserve the local energy current and normal force of the matched pulse? Here we test the **moments** a substitute would need. This question survives even if a different spectrum or several different angles can be used at each instant.

## Assumptions for this test only

Keep the emitter, power law, source clock and fixed radius of the [steered example](solution.md). Assume passive, independent, outward, massless thermal ports into vacuum in the local four-space continuum. Let the dimensionless current available from the entire hemisphere at each time considered be at most $4484$. This grants the [previous benchmark](../HDBLAST_JOINT_EMISSION_20261219/junction.md) its full initial capacity throughout the interval even if it cools. The bound is a chosen physical condition, with no implication for an arbitrary driven emitter. Drop the entropy requirement entirely.

Write $D=1-c$ for an individual particle, with $c$ its emitter-frame cosine. Use **energy flux weights**, so the required mean is $d=1-C=\delta h(s)$. From $v=\sin\theta$ and the fully occupied measure $3v^2\,dv$, the normalized angular capacity is
$$
 w(D)\,dD=3(1-D)\sqrt{2D-D^2}\,dD,\qquad 0\le D\le1.
$$
Averaging over frequency and tangential orientations leaves a transmission between zero and one. Hence the probability density of $D$ in the actual outgoing flux is bounded by $w(D)/f$, where $f=J/4484$. This remains true if the frequency filter depends on direction.

## Two finite intervals where even the first moment fails

To minimize $\langle D\rangle$, use the smallest $v$ first. Moving occupation inward from a larger $v$ to an unused smaller $v$ can only lower the average. Filling through $v=f^{1/3}$ and using $1-\sqrt{1-v^2}\ge v^2/2$ gives
$$
 \langle D\rangle\ \ge\ \frac{1}{f}\int_0^{f^{1/3}}\frac{v^2}{2}\,3v^2\,dv
 =\frac{3}{10}f^{2/3}.
$$
If $f>1$ the required power already fails. On $0.52\le s\le0.697$ the uninterrupted law gives $J>0.14$, so $\langle D\rangle>0.00029$. Throughout the **two intervals** $[0.52,0.54]$ and $[0.68,0.697]$, even the top of the [match bracket](bounds.md) requires $d<0.00010$. These intervals include times when the prescribed angle is strictly positive.

At fixed $J$ the normal stress falls short of the required $CJ$ by more than $0.14(0.00029-0.00010)=0.0000266$ per face. The integrated shortfall **over those two intervals** exceeds $9.8\times10^{-7}$ per unit emitting area. At fixed radius and surface density the emitter pressure would have to be reduced by more than $7.7\times10^{-6}$ there, from $\Delta p_e=e\,\Delta P_e/(3b)$ and $b\le A$. This shows why simply replacing the ideal cone by a thermal angular distribution at the same power and pressure fails.

## Where a first-moment test is insufficient

For any mean, the global bound $w\le3/2$ gives $\Pr(|D-d|\le u)\le3u/f$ even for intervals cut off at the endpoints. Integrating this tail bound to $u=f/3$ gives ${\rm Var}(D)\ge f^2/27$. A much stronger estimate is possible on the plateau. The [discrete mode count](../HDBLAST_JOINT_EMISSION_20261219/radial.md) allows a separate monopole and needs its own analysis.

At $s=0.62$ the required deficit is in $[0.0027877,0.0027881]$ and $J>0.157$. If the mean is matched, put $f_* = 0.157/4484$. The function $w$ is concave on the interior, since for $c=1-D$ its second derivative is $3c(2c^2-3)/(1-c^2)^{3/2}$. Its value at the mean is below $W=0.225$. For $0\le u\le f_* /(2W)$ the symmetric interval lies inside the hemisphere, so Jensen's inequality gives
$$
 \Pr(|D-d|\le u)\ \le\ f_*^{-1}\!\int_{d-u}^{d+u}w(x)\,dx
 \le 2uW/f_* .
$$
Using the tail integral of the squared deviation,
$$
 {\rm Var}(D)\ge\int_0^{f_* /(2W)}2u(1-2uW/f_*)\,du
 =\frac{f_*^2}{12W^2}>2\times10^{-9}.
$$
This width changes the stress even if the first moment is held fixed. For energy density $\rho$, flux $J$ and normal pressure $P$ of the outgoing distribution, $\rho/J=\langle 1/c\rangle$ and $P/J=C$. Expand $1/c$ exactly around $C$. The term linear in $c-C$ averages to zero, giving
$$
 \frac{\rho P-J^2}{J^2}
 =\left\langle\frac{(c-C)^2}{cC}\right\rangle
 \ge\frac{{\rm Var}(D)}{C}>2\times10^{-9}.
$$
The cold solution has a vanishing determinant in this frame. Thus even a moment-matched thermal replacement cannot preserve the rank-one stress that makes each ray carry a constant gravitational mass label. This lower bound alone gives no lower bound on a measured flux difference.

## Scope and next calculation

[width.py](width.py) encloses the source coefficients by rational squaring and the exponential by 22 Taylor terms beyond the constant with the degree-23 remainder. The surface density decreases with $s$ and lies below $g/16$ over the tested interval, hence $J_0$ is decreasing there. The endpoint checks and $\sin x\le x$ suffice.

A finite-width trial should report the pressure change it allows, evolve at least two independent directions in the same geometry, monitor the determinant and compare received flux, heat and work again. These bounds exclude copying a particular schedule within a particular port model. They leave open a modified pressure history, extra stresses, a driven coherent source, a different capacity, or another schedule producing the same measured mean.

## Sharp control at fixed mean

There is also an exact solution of the angular optimization when the prescribed pair of moments is feasible. Change variables to $q=v^3$ so the unfiltered capacity is uniform on $[0,1]$ and $D(q)=1-\sqrt{1-q^{2/3}}$. At fixed fraction $f$ fill a contiguous interval $[q_0,q_0+f]$ at full occupation. Increasing $q_0$ increases its mean deficit continuously from the smallest possible to the largest possible. Thus a feasible mean selects such a band.

Write $a,b$ for the endpoint deficits of that band. For any convex cost $\phi(D)$ subtract its secant line between $a$ and $b$. The remainder is nonpositive inside and nonnegative outside. Multiplying it by an alternative transmission minus the band transmission gives a nonnegative product everywhere. The subtracted line integrates to zero against that difference by the common mass and mean. Thus this band minimizes **every convex cost** at those moments, including variance and $1/(1-D)$, hence also the stress determinant normalized by $J^2$. A finite endpoint cost or an integrable limiting argument suffices. This comparison ignores any additional entropy requirements.

For $f=0.157/4484$ and $d=0.00278787984464$, a numerical bisection and Simpson calculation in [width.py](width.py) gives a deficit band of approximately $[0.00270908,0.00286595]$, minimum variance $2.05030\times10^{-9}$ and minimum normalized determinant $2.06178\times10^{-9}$. This relaxed numerical comparison checks the scale of the rigorous bounds above.

# A clock separates two mixtures before either returns to the emitter

[Study](README.md) · [Coupled equations](evolution.md) · [Independent calculation](clock.py) · [Weak-pulse results](clock.csv)

**Two reflection laws can give the same local stress for every incident intensity and still predict different receiver clocks.** Their particles occupy the gap differently. The lapse between the shells depends on that distribution, and the clock difference starts while all reflected particles are still in flight.

## Two reflection laws

At each departure, return a fraction $f=1/2$ of the incident energy. Average over the **returned crossing energy**, with $\mu$ the inward normal speed in the receiver frame. The shares here sum to one within each row.

| Law | Slower speed and share | Faster speed and share | $\mathbb E\mu$ | $\mathbb E(1/\mu)$ | $\mathbb E\psi$ |
|---|---|---|---:|---:|---:|
| A | $1/2$ with $1/4$ | $1$ with $3/4$ | $7/8$ | $5/4$ | $1/24$ |
| B | $1/5$ with $1/28$ | $9/10$ with $27/28$ | $7/8$ | $5/4$ | $11/456$ |

Here $\psi(\mu)=(1-\mu)^2/(1+\mu)$ and $\Delta\mathbb E\psi=1/57$, taking A minus B. Per unit incident intensity, both give bulk energy density $1+f\mathbb E(1/\mu)=13/8$, net flux into the receiver $1-f=1/2$, normal pressure $1+f\mathbb E\mu=23/16$ and each tangential pressure $f\mathbb E(1/\mu-\mu)/3=1/16$. Actual intensities can differ as the two solutions evolve.

## Leading clock difference

Use the [same initial data and junction laws](evolution.md) in both problems. Write $C=d\tau/du=a_R X_R$ with $X_R=R(\sigma+k)$, and let $a_0$, $R_0$, $X_0$ and $C_0=a_0 X_0$ denote initial values. The gap starts empty with radially constant lapse. Assume a regular expanding solution, a common emitter program, the same receiver equation of state and a launch

$$
 L(u)=L_N u^N+O(u^{N+1}),\qquad L_N>0,\quad N\ge1 .
$$

Take fixed finite mixtures of positive normal speeds, equal $f$ and equal mean speed $\bar\mu$. Work near $u=0$ before a reflected ray reaches the emitter or revisits the receiver. Assume smooth branches, bounded metric and shell rates, and label spacings bounded away from zero. Then

$$
 \boxed{\displaystyle
 \frac{C_A(u)-C_B(u)}{C_0}
 =\frac{6a_0^2 f L_N X_0^3\,\Delta\mathbb E\psi}
 {R_0^4 C_0(N+1)(N+2)(N+3)}\,u^{N+3}
 +O(u^{N+4}) .}
$$

Matching the inverse moment makes the density and tangential pressure agree per unit intensity. The clock formula requires only the common mean speed and fraction. For these two laws A runs faster at sufficiently small positive age. The accumulated proper-time difference has one extra power of $u$ and a further divisor $N+4$. Neither sign is asserted at a general later epoch.

## Two exact integral equations

Use $B=\sum B_i$, $H=\sum B_i q_i$, $T=\sum B_i q_i^2$ and $B_i\,dr=N_i p_i\,dv$ from [the ray equations](evolution.md). Define

$$
 Z=\int_s^R \frac{B}{r^2}\,dr,\quad
 g_0(r)=2r+1/r,\quad g_i=g_0-2q_i/r,\quad
 J(r)=\int_s^r \frac{a}{z^2}\left[g_0(z)B-\frac{2H}{z}\right]dz .
$$

All fields in the last integrand are at $(u,z)$. Write $J_R=J(R)$ and $\delta_i=(Bq_i-H)/r^2$. The radial lapse constraint and momentum equation imply

$$
 a_R=a_s e^{2Z},\qquad
 \frac{d}{du}\log(p_i/x_i^2)=a(g_i+\delta_i)
$$

along a fixed departure label. The weighted interaction $\sum_i B_i\delta_i$ vanishes. Differentiating $Z=\sum_i\int_0^u N_i(v)p_i/x_i^2\,dv$ gives

$$
 Z'=I_0+J_R,\qquad
 I_0=\frac{fL}{C X_R R^2}(1+\bar\mu).
$$

The new upper label gives $I_0$. For an interior upper radius moving with ray $i$, the same differentiation adds the relative flux $\sum_j(V_i-V_j)B_j/r^2$ instead, with $V_i=a(q_i-h)/2$. Thus the lapse derivative along that ray is

$$
 \frac{\dot a_i}{a}=\frac{a_s'}{a_s}+2J(r)+a\delta_i .
$$

To differentiate $J_R$, use its label integrand $N_i a p_i g_i/x_i^2$. Since $\dot q_i=-2q_i(\dot p_i/p_i+V_i/r)$, the terms after removing the common lapse derivative obey

$$
 (g_i+2\delta_i)g_i+\dot g_i/a
 =P_0+P_1 q_i+3q_i^2/r^2+2g_0\delta_i ,
$$

$$
 P_0=g_0^2-h(1-1/(2r^2)),\qquad
 P_1=-6-\frac{15}{2r^2}+\frac{7m}{r^4}.
$$

The last interaction again sums to zero. The common lapse term integrates using $\int_s^R 2J\,\partial_r J\,dr=J_R^2$. Including the new departures gives the second equation,

$$
 J_R'= I_1+\frac{a_s'}{a_s}J_R+J_R^2+K,\qquad
 K=\int_s^R\frac{a^2}{r^2}
      \left[P_0 B+P_1 H+\frac{3T}{r^2}\right]dr,
$$

$$
 I_1=\frac{fL a_R}{C X_R R^2}
 \left[g_0(R)(1+\bar\mu)-\frac{2X_R^2}{R}(1-\bar\mu)\right].
$$

In particular the coefficient of $T$ in the volume integral is $3a^2/r^4$. These two equations retain the metric response, including the change of lapse along each ray.

## Why motion and backreaction preserve the coefficient

The occupied region has width $O(u)$ at first. In label integrals over $0\le v\le u$, the factors $r,a,m,p_i,q_i$ differ from their respective initial launch values by $O(u)$ uniformly. This follows from the bounded rates and regular departure data. The weights are $N_i(v)=f_i L_N v^N/C_0+O(v^{N+1})$, with $f_i$ the fraction of incident energy in that direction. At launch the three needed products are

$$
 p_i=\frac{1+\mu_i}{X_R},\qquad p_i q_i=X_R(1-\mu_i),\qquad
 p_i q_i^2=X_R^3\psi(\mu_i).
$$

Replacing the smooth factors in $K$ by their initial values costs $O(u^{N+2})$. The first two products have common averages, even though the ray positions differ. Consequently

$$
 \Delta K=
 \frac{3a_0^2 f L_N X_0^3\,\Delta\mathbb E\psi}{R_0^4 C_0(N+1)}
 u^{N+1}+O(u^{N+2}) .
$$

Before any hit, the emitter sees only its prescribed fresh power, so $a_s$ and $a_s'$ are common. At the receiver take $Y=(R,\rho,m_R)$. Its equations include

$$
 m_R'=-4CR^4(\sigma j+kP),\qquad
 j=(1-f)\frac{L}{R^3 C^2},\qquad
 P=(1+f\bar\mu)\frac{L}{R^3 C^2}.
$$

Together with $R'$ and $\rho'$ these give the same smooth function $Y'=F(u,Y,Z)$ in both cases, since $C=a_s e^{2Z} X_R(Y)$. In particular the receiver mass is allowed to evolve. The injections $I_0,I_1$ are common functions of $(u,Y,Z)$ with differences bounded by a constant times $u^N(|\Delta Y|+|\Delta Z|)$.

All differences start at zero. The integral equations and Grönwall's inequality first give $(\Delta J_R,\Delta Z,\Delta Y)=O(u^{N+2})$ from the forcing $\Delta K$. Substitution into $Z'$ improves $\Delta Z$ to $O(u^{N+3})$. The wall equation then gives $\Delta Y=O(u^{N+4})$. Keeping the leading terms gives

$$
 \Delta J_R'=\Delta K+O(u^{N+2}),\qquad
 \Delta Z'=\Delta J_R+O(u^{N+3}),\qquad
 \frac{\Delta C}{C_0}=2\Delta Z+O(u^{N+4}).
$$

Two integrations yield the stated coefficient with both shells moving.

## An independent weak-pulse check

Run **python3 -IB clock.py** beside [clock.csv](clock.csv), or supply a new output filename to regenerate the table. The script first checks the angular averages and the polynomial identity above with exact rational arithmetic. After multiplying by $r^4$, the latter has degrees at most $(6,1,2,1)$ in $(r,m,q_i,\delta_i)$. The grid has one more distinct point than each degree.

The numerical check uses a separate calculation to first order in a pulse amplitude $\epsilon$. Choose a time $U$ with $dU/du=a_s/a_0$ so the vacuum lapse is constant. In these coordinates the radial stress coefficient is $L(du/dU)^2$. Since $U=u+O(u^2)$, prescribing this coefficient as $\epsilon U^N$ leaves the leading power and coefficient in emitter age unchanged. Below, the time arguments and rates in the check refer to this vacuum coordinate.

The background has $m=8$ and an expanding vacuum receiver with $R'=a_0 X_R Rk$. At first order in the **difference** the changes in $m_R$ and $\rho$ vanish because the input pressure and flux agree on that background. The pulse already supplies one factor of $\epsilon$, so the first variation of $Z$ uses unperturbed rays.

For a departure at $v$ write $p_v$ for its initial momentum and put $z=1/r$, $d=p_v R(v)^2/(p r^2)$. Direct propagation uses

$$
 \dot z=\frac{a_0}{2}
 \left(1+z^2-mz^4-\frac{\ell^2 d^2}{p_v^2 R(v)^4}\right),\qquad
 \dot d=a_0 z(1-2mz^2)d .
$$

The code integrates the signed difference of $p/r^2=p_v R(v)^2 z^4/d$ over departures with weights $f_i v^N/C(v)$, obtaining $Z_1=\partial_\epsilon\Delta Z|_0$. The linearized displacement is $R'\eta$ with $\eta'=2Z_1$, $\eta(0)=0$, from varying the vacuum radius equation. Hence the clock response is $(2C Z_1+C'\eta)/C_0$ using the vacuum $C$. The calculation uses 60-digit decimal arithmetic and never differentiates the $Z$ integral.

| Launch exponent | Predicted coefficient per $L_N$ | Response divided by leading term at $U=10^{-3}$ | Same ratio at $U=10^{-6}$ |
|---|---:|---:|---:|
| 1 | 0.00139947889442 | 0.99797311 | 0.99999796 |
| 2 | 0.00055979155777 | 0.99742040 | 0.99999741 |

Doubling the number of Boole quadrature panels from one to two and the number of fourth-order Runge–Kutta steps from two to four changes the ratios by less than $2.7\times10^{-8}$. This tests the leading coefficient in the weak-pulse limit only. The [tabulated program](launch.csv) has a linear first segment with $L_1\simeq0.034178$. Its predicted leading relative rate difference at the first knot $u=0.000125$ is about $1.17\times10^{-20}$. Direct subtraction of ordinary double-precision clock readings cannot resolve that scale. No finite-window error bound follows from this expansion.

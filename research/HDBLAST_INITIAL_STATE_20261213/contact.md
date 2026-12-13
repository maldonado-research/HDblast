# Preparing the state consistently at contact

**A preparation that removes both leading high-momentum transients is compatible with the initial shell equations at each of the finite cutoffs tested.** The initial accelerations are unique in a stated box for each fixed prescription. Selection by an incident wave and convergence of the subsequent shell evolution as the regulator changes remain open.

Use the two wave profiles, both contact signals and both energy conventions of [the finite shell calculation](logshell.md). All cutoffs here satisfy $4\times10^6\le K\le2.5\times10^{10}$, with the appropriate lower limit for the geometry. Write $R=10^6$. At each position and canonical momentum use the [negative and positive projectors](uv.md) $N_0,P_0$, and the graph from the negative space to the positive space with slope
$$
 J=J_1+\mathbf{1}_{|p|\ge R}J_2,\quad
 J_1=\frac{P_0\Gamma(v_0)N_0}{4i\omega_0^2},\qquad
 J_2=\frac{P_0\Gamma(v'_0-3(\omega'_0/\omega_0)v_0)N_0}{8\omega_0^3}.
$$
Fill the graph with both spins. The lower edge $R$ is a convenient choice that limits the change to the already small excitation. The graph with just $J_1$ is also permitted in the finite shell calculation. These are constructed states.

## Why this graph

In [the current proof](current.md), $J_1=L_1(0)$ and $J_2=L_2(0)$. For the second identity, differentiate $W^\dagger\Gamma(v)W$ and use
$$
 P[\Gamma(v),G]N=2\omega' PGN=-(\omega'/\omega)P\Gamma(v)N.
$$
The other two powers come from differentiating $\omega^{-2}$. For a prescribed $C^4$ history the two-term graph removes the initial oscillatory block through order $r^{-3}$ at all large radii $r$. The only nonintegrable vector term left is the local $\Pi_e v'/(2r^3)$. After its log subtraction the vector remainder has integrable tail $O(1/K)$ uniformly **including contact**. The finite-part energy work identity therefore holds from time zero. This statement is for a fixed history independent of $K$.

## Unknown accelerations

The second term in the graph uses $v'_0$ and thus depends on initial accelerations that the state itself can affect. Use a trial two-vector $d$ for $y'(0)$ in conformal time and a trial scalar $h$ for $\dot H(0)$ in proper time. On the compact convex set $|d|\le10^{-12}$, $|h|\le1000$ put
$$
 v_0=(0,m'_0),\quad m'_0=\mu H_0/\lambda,\qquad
 v'_0=(P_{\rm wave}d,\ \mu(h+2H_0^2)/\lambda^2).
$$
Here $\alpha_0=1$, $y_0=0$, $P_{\rm wave}$ is the site profile matrix and $H_0$ is the contact expansion rate. Since $\|P_{\rm wave}\|\le\sqrt{13}$, $|H_0|<.000046$ and $\lambda>452540941$,
$$
 |v_0|<2.92\times10^{-14},\quad
 |v'_0|+3|v_0|^2/.28<4\times10^{-12},\qquad
 \|J\|_{\rm op}\le3\times10^{-14}/(4\omega_0^2).
$$
The last inequality uses the extra $1/\omega_0$ in $J_2$ only above $R$. The squared positive projection of the two occupied states is at most $2\|J\|_{\rm op}^2$. Since $F_0=0$ and $\mu>.28$,
$$
 D(0)\le \frac{q^2(3\times10^{-14})^2}{8\pi^2}
  \int_0^K \frac{r^2\,dr}{(r^2+\mu^2)^{3/2}}
 \le\frac{q^2(3\times10^{-14})^2}{8\pi^2}\operatorname{asinh}(K/.28)
 <3\times10^{-29}.
$$
This is below the $10^{-28}$ allowance for either finite prescription.

The $J_1$ graph alone produces zero electric current at contact by rotational symmetry of the momentum ball and the mass-only slope. Adding $J_2$ changes the occupied projector in operator norm by at most $\|J_2\|_{\rm op}$ on the affected region. Indeed any unit graph vector $(x,Jx)$ is within $\|J_2\|_{\rm op}$ of $(x,J_1x)$ on the other graph, and conversely. The norm of a difference of two orthogonal projectors equals the larger of these directional gaps, as follows by squaring the difference in the decomposition of either projector.

Tracing the change against $\Gamma(a)$ for any unit spatial vector $a$ costs at most four times that projector error. The normalized volume projection onto the orthonormal wave columns is a contraction from spatial $L^2$. Thus the original electric current has norm
$$
 |\mathcal J_0|\le
 \frac{q^2}{4\pi^2}(4\times10^{-12})\log(K/R)<1.1\times10^{-13}.
$$

## Closing the initial equations

With these states compute the new accelerations from the right sides in [the shell calculation](logshell.md), using the archived gap mass or the exact gap adjustment consistently. The wave output is
$$
 d_{\rm out}=\frac{-\operatorname{diag}(c_n)x_0-\mathcal J_0}{1-Z},
 \qquad c_n=n/(a_0\lambda).
$$
Here $u_0=g_0=0$, $|x_0|\le3.17\times10^{-18}$ and $0\le Z<.04$. This gives $|d_{\rm out}|<10^{-12}$. Compute $h_{\rm out}$ with the mass derivative term moved to the left, as in the shell proof. Its pointwise estimate gives $|h_{\rm out}|<1000$ already at contact, since the initial energy bound holds for every trial pair. The calculation uses the original $M$ from the trial state, with the explicit subtraction proportional to $\dot H$ absorbed on the left.

All assignments are continuous in $(d,h)$ by finite integration of bounded continuous functions of these variables. The domain at $R$ is fixed. Brouwer's theorem gives a fixed point. Starting with such a graph, the [finite bound](logshell.md) applies. For fixed finite $K$ the local spinors form a bounded field of finite matrices with locally Lipschitz evolution away from zero mass and the shell singularities. The right sides involve bounded integrals over finite measure, and both modified acceleration coefficients stay away from zero. Unitary evolution and the shell estimates permit continuation through the stated interval with the given piecewise interpolated signal.


## Uniqueness within the trial box

Use the Euclidean distance $s_*$ on trial pairs in the fixed model units. Orthonormality gives $\|\delta v'_0\|_{L^2}\le s_*$, since the coefficient of $\delta h$ is $\mu/\lambda^2<1$. The two graph slopes differ by at most $|\delta v'_0|/(8\omega_0^3)$ on the high tail and agree elsewhere. The projector comparison gives
$$
 |\delta\mathcal J_0|,\ |\delta M_0|
 \le\frac{q^2}{4\pi^2}\log(K/R)s_*<.024s_*,
 \qquad |\delta D(0)|\le\frac{q^2 K}{4\pi^2}s_*<6\times10^7s_* ,
$$
where strict estimates here and below are for $s_*>0$. For the energy use the trace against $H$ of norm $\omega_0$ and $\int_R^K r^2/\omega_0^2\,dr\le K$. The mass derivative carries a factor $\mu<1$.

It follows that $|\delta r_+|=|\delta\widetilde E|<1.3\times10^{-17}s_*$, $|\delta\mathcal T_+|<5\times10^{-27}s_*$ and $|\delta\Delta|\le3|\delta\widetilde E|$ whether the gap mass is fixed or the constraint is exact. The output equation for $\dot H$ gives
$$
 |\delta h_{\rm out}|
 \le20|\delta\widetilde E|+2|\delta\mathcal T_+|<10^{-15}s_* .
$$
To verify the factor 20, the term $2\widetilde E(2+\widetilde E)$ costs at most 5, the residual costs at most 6, the pressure term costs at most 6 besides the trace variation, and the change in the left coefficient costs at most $2\xi\cdot1000<1$. The coefficient itself is at least one. Together with $|\delta d_{\rm out}|<(.024/.96)s_*$ this gives a contraction factor below .026. Thus iteration from any trial pair in the box converges to the unique fixed point there.

The [contact limit](contactlimit.md) extends the subtracted initial equations to arbitrarily large radii. The stronger uniform convergence statement above concerns the same smooth prescribed history at every cutoff. It cannot be applied to the family of coupled solutions without additional uniform control. The [arithmetic checker](contact.py) verifies the margins used here.

# How fast can field stress change the radial momentum?

[Overview](README.md) · [Background, notation and conservation](balance.md)

Assume the same prescribed expanding geometry and conservation law. Replace the kinetic inequalities by the dominant energy condition. This allows negative tangential pressure. In an orthonormal frame the energy current associated with every future causal observer vector is future causal or zero. A bound on the rate of change survives even when monotonicity of $C$ fails.

## A bound for general causal stress

For $E>0$ put $z=P/E$, $v=j_r/\rho$, and $\theta=\arccos z$. Angle brackets denote the average with weight $\rho\,a^4 d^4x/E$. Expressions containing $1/\rho$ are evaluated only on positive density. The radial balance gives

$$
 z'=-\mathcal H z\left\langle 1-\frac{S_{rr}}{\rho}\right\rangle
 +\left\langle(\mathcal H z+1/r)\frac{\tau}{\rho}\right\rangle .
$$

Apply the dominant energy condition to the null vectors $(1,\pm n)$ and project the resulting currents on $n$. The inequalities $|j_r\mp S_{rr}|\le\rho\mp j_r$ give $2|j_r|-\rho\le S_{rr}\le\rho$. For any unit tangent $u$, the currents from $(1,\pm u)$ have components $(\rho\mp j_u,j\mp S u)$. Reflect the $u$ component of one spatial current and average the two future causal vectors. The time component becomes $\rho$, the radial component $j_r$ and the tangent component has absolute value $|S_{uu}|$. Hence

$$
 j_r^2+S_{uu}^2\le\rho^2,\qquad
 |\tau|\le3\rho\sqrt{1-v^2}.
$$

The factor three counts tangent directions on a sphere in four spatial dimensions. Use $\langle 1-S_{rr}/\rho\rangle\le2(1-|z|)$ and $\langle1-v^2\rangle\le1-z^2$. Cauchy–Schwarz on the last term of $z'$ now gives the integrated estimate

$$
 |\theta(\eta_2)-\theta(\eta_1)|
 \le\int_{\eta_1}^{\eta_2}
 \left[
 2\mathcal H |z|\sqrt{\frac{1-|z|}{1+|z|}}
 +3\sqrt{\left\langle(\mathcal H z+1/r)^2\right\rangle}
 \right]d\eta .
$$

First differentiate $\arccos((1-\epsilon)z)$ for $0<\epsilon<1$. The right side still bounds the derivative in absolute value, including at $|z|=1$ where the estimate forces $z'=0$. Integrate and pass to the limit. For an initially outward null pulse, $J/E\le\sin\theta$. Reaching $J/E\ge q$ requires an integrated right side at least $\arcsin q$. Here the denominator is the instantaneous energy.

## An outgoing scalar attains the initial rate

Take a real massless minimally coupled scalar with radial profile. In conformal coordinates put $u=\partial_\eta\phi$, $w=\partial_r\phi$. The scalar satisfies

$$
 u'=\partial_r w+3w/r-3\mathcal H u,\qquad w'=\partial_r u.
$$

Its stress components are

$$
 \rho=S_{rr}=\frac{u^2+w^2}{2a^2},\qquad
 j_r=-\frac{uw}{a^2},\qquad
 p_{\rm tan}=\frac{\tau}{3}=\frac{u^2-w^2}{2a^2}.
$$

This stress obeys dominant energy. For example, in any observer frame the energy density is half the sum of the squared time and spatial derivatives and dominates their product. Choose nonzero smooth annular data $\phi_0=f(r)$, $u_0=-f'(r)$, with the derivative of $f$ taken in radius. Initially the stress is precisely outgoing null dust. Put $k=\mathcal H_0+1/r$. The wave equation gives

$$
 (u+w)'_0=3k w_0,\qquad
 p_{{\rm tan},0}'=-3k w_0^2/a_0^2 .
$$

Where the pulse has energy, the tangential pressure immediately becomes negative. Since $\rho-j_r=(u+w)^2/(2a^2)$, at small positive conformal time increment $s$,

$$
 1-z=\frac92\langle k^2\rangle_0 s^2+O(s^3),\qquad
 \theta=3\sqrt{\langle k^2\rangle_0}\ s+O(s^2).
$$

This matches the initial angular rate bound. It proves sharpness of the transverse coefficient at the outgoing endpoint. It does not establish optimality of the first term away from that endpoint. In the scalar example $\sqrt{\rho^2-|j|^2}=|p_{\rm tan}|$, so $J/E=3\langle k\rangle_0 s+O(s^2)$. The two slopes generally differ. A coherent classical wave already gives a positive $J$ in the absence of particles in thermal equilibrium.

The [exact series](series.py) sets the initial radial derivative $w_0$ equal to the annular polynomial $(r-1)^{10}(2-r)^{10}$ for $1<r<2$, extended by zero, and $a=1+c\eta$. Its finite regularity suffices for the indicated derivatives. The initial squared angular rates are $258/65$ for $c=0$ and $1619/65$ for $c=1$. The [numerical replay](scalar.md) evolves different smooth data in flat spacetime.

## A shell's own tension

Consider a separate setup with a spherical timelike test shell in a bulk satisfying dominant energy and $\tau_{\rm bulk}\ge0$. Require total distributional stress conservation in the prescribed metric without external supply. Define the nonnegative deficit $D=E-P$. Exactly,

$$
 D'=\int_a\left[\mathcal H(j_r-S_{rr})-(\mathcal H+1/r)\tau\right].
$$

Since $j_r-S_{rr}\le\rho-j_r$, the bulk part of this expression is at most $\mathcal H D_{\rm bulk}$. For a normally moving shell of comoving radius $R>0$, speed $v_s=R'$ with $|v_s|<1$, proper surface density $\sigma$ and isotropic surface pressure $p_s$ with $|p_s|\le\sigma$, put $\gamma_s=(1-v_s^2)^{-1/2}$ and $\mathcal A=2\pi^2(aR)^3$. Boosting the rest stress along the normal and converting the proper normal delta function to the slice gives

$$
 E_s=\gamma_s\sigma\mathcal A,\quad P_s=v_s E_s,\quad
 \int_a S_{rr,s}=v_s^2 E_s,\quad \int_a\tau_s=3p_s\mathcal A/\gamma_s.
$$

In fact a proper normal displacement is $\gamma_s a\,dr$ at fixed time, giving the inverse Lorentz factor on integration. The shell contribution to the total deficit derivative is

$$
 \left[\mathcal H v_s-3(\mathcal H+1/R)(1+v_s)p_s/\sigma\right]D_s
 \le (7\mathcal H+6/R)D_s.
$$

Use zero for a vanishing shell. These terms are contributions to the combined balance, since forces exchanging momentum between shell and bulk can act on either separately. All expressions for singular layers use densities relative to a common positive measure. No squared delta functions occur. Integration yields

$$
 D(\eta)\le D_0\left(\frac{a(\eta)}{a_0}\right)^7
 \exp\left(6\int_{\eta_0}^{\eta}\frac{d\xi}{R(\xi)}\right).
$$

With zero initial deficit, finite integrated coefficients and the stated conservation law, the shell cannot acquire positive timelike energy from its own tension and purely outward null matter alone. An existing wall under tension already has energy. A singular start at the origin, external impulse, negative tangential stress in the bulk or a self-gravitating junction needs separate treatment. The scalar example violates the bulk sign assumption.

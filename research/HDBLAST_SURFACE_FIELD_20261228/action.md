# Reflection, pressure and charge from a local wall action

[Exact arithmetic checks](action.py) · [Two-shell conventions](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md) · [Angular sector](../HDBLAST_ANGULAR_RESPONSE_20261228/model.md)

## Dynamics of the common trace

Keep both interiors and the round receiver metric $h=-d\tau^2+R^2d\Omega_3^2$. Identify their scalar traces in the same internal frame and consider mirror-symmetric data. With one canonical bulk action on each side, take the **total** wall action to be
$$
 I_\Sigma=-\int_\Sigma\sqrt{-h}\left[T+Z\left(h^{ab}\partial_a\Phi\cdot\partial_b\Phi+\mu^2|\Phi|^2\right)\right]d^4x,
 \qquad T=9/8,\quad Z>0,\quad\mu^2\ge0.
$$
Thus each side contributes a coefficient $Z/2$ for the quadratic terms. $Z$ has dimensions of length in canonical bulk normalization. Use AdS units throughout. This is a classical model choice. The localized degree of freedom is the boundary trace of the bulk field.

For outward normals from the interiors, bulk variation at the receiver gives $-\sum_i n_i\Phi\cdot\delta\Phi$. The surface variation gives $2Z(\Box_h-\mu^2)\Phi\cdot\delta\Phi$. For mode $j$ let $\lambda_j=j(j+2)$, $\Omega_j^2=\mu^2+\lambda_j/R^2$, $k=\dot R/R$ and $v_j=\dot\Phi_j$. Each coefficient has two real copies. In the symmetric sector the result on each side is
$$
 n\Phi_j+Z(\dot v_j+3kv_j+\Omega_j^2\Phi_j)=0.
$$
Write $S=(U-n)\Phi$ for the incoming characteristic and $B=(U+n)\Phi$ for the returned one, without area factors. Then
$$
 n\Phi=v-S,\qquad B=2v-S,\qquad
 \dot v_j=(S_j-v_j)/Z-3kv_j-\Omega_j^2\Phi_j.
$$
This replaces the prescribed reflection amplitude. For different incoming data on opposite faces one would drive the common trace with their average and calculate each returned wave separately.

## Energy, force and internal rotation

Set $D=\sum_j\lambda_j|\Phi_j|^2/R^2$, $M=\mu^2|\Phi|^2$. The round angular sector has isotropic summed gradient stress, giving the factor $1/3$ in the tangential pressure. Metric variation yields the two-sided matter density and pressure
$$
 \rho=Z(|v|^2+D+M),\qquad p=Z(|v|^2-D/3-M).
$$
Add the tension once, with $\sigma=T+\rho$ and total pressure $-T+p$. On **one** face the incoming current and bulk normal stress are
$$
 J=v\cdot(S-v)=(|S|^2-|B|^2)/4,\qquad
 P=(|v|^2+|v-S|^2-D)/2.
$$
The wall equation implies $\dot\rho+3k(\rho+p)=2J$ since $\dot D=2\sum_j\lambda_j\Phi_j\cdot v_j/R^2-2kD$. Consequently
$$
 k^2=\sigma^2-1-R^{-2}+m_R/R^4,\qquad
 \dot m_R=-4R^4(\sigma J+kP),\qquad
 \dot k=R^{-2}-2m_R/R^4-3\sigma(\rho+p)-2P .
$$
Here $m_R$ is the endpoint mass parameter in one gap. The last equation follows on differentiating the first on the expanding branch and substituting the two balances. From an empty wall,
$$
 R^3\rho+\int 3kR^3p\,d\tau=\int 2R^3J\,d\tau .
$$
The work is signed. Expansion can feed a negative-pressure state. With **density** weights, $\int 2J\,d\tau=\rho+\int3k(\rho+p)\,d\tau\ge0$ on expansion even if the wave returns energy temporarily.

The common rotation of the two real copies now has an explicit carrier. Assign half the surface charge to each interior,
$$
 q=ZR^3\sum_j\Phi_j\times v_j,\qquad
 \dot q=R^3\sum_j\Phi_j\times(S_j-v_j).
$$
The cross product is the two-dimensional determinant. This is exactly the current needed in the one-gap charge balance. Cauchy's inequality and $|v|^2+D+M\ge2\Omega_{\min}|\Phi|\,|v|$ give $\rho\ge2\Omega_{\min}|q|/R^3$. The bound is sharp at an instant for circular motion in a lowest mode with $v$ a quarter turn of $\Omega_{\min}\Phi$. There $p/\rho=\lambda_{\min}/[3(\mu^2R^2+\lambda_{\min})]$. Even $p=\rho/3$ at zero mass can occur in a single coherent configuration.

## Reflection at fixed radius

Freeze $R$, put $k=0$ and drive one mode with frequency $\omega>0$ using $e^{i\omega\tau}$. With $\Omega^2>0$ the transient decays since the poles solve $Zs^2+s+Z\Omega^2=0$. The steady ratio of the two characteristics is
$$
 r=\frac{B}{S}=\frac{i\omega-Z(\Omega^2-\omega^2)}{i\omega+Z(\Omega^2-\omega^2)},\qquad |r|=1 .
$$
The phase delay of a narrow envelope, evaluated by the negative phase derivative, obeys
$$
 -\frac{d\arg r}{d\omega}
 =\frac{2Z(\Omega^2+\omega^2)}{\omega^2+Z^2(\Omega^2-\omega^2)^2}
 =\frac{\langle\rho\rangle}{\langle |S|^2/2\rangle}.
$$
The last equality follows from the trace amplitude $S/[i\omega+Z(\Omega^2-\omega^2)]$ for phasor input $S$. The denominator on the right counts incident characteristic power on both sides. The delay integrates to $2\pi$ over positive frequency since the argument of $i\omega+Z(\Omega^2-\omega^2)$ changes from zero to $\pi$. These are local characteristic ratios in the symmetric channel. An asymmetric experiment with transmission, a moving shell or a distant detector requires a separate calculation.

The time-dependent problem permits a test without differentiating $v$. For any smooth weight $w$ and one scalar component, integration by parts gives
$$
 \int wR^3(S-v)d\tau=Z\left([wR^3v]-\int \dot w R^3v\,d\tau+\lambda\int wR\Phi\,d\tau\right)
 +Z\mu^2\int wR^3\Phi\,d\tau.
$$
Two windows with linearly independent coefficient rows recover $Z$ and $Z\mu^2$ in ideal data. Additional windows or degrees test the same pair. This needs phase-resolved traces. Near dependence makes the recovery sensitive to errors.

## A short-time test

Use an initially empty wall with zero trace, an expanding regular solution and $S=s_1\tau+o(\tau)$, $s_1\ne0$. Integration gives $v=s_1\tau^2/(2Z)+o(\tau^2)$ and $\Phi=s_1\tau^3/(6Z)+o(\tau^3)$. The first return is $B=-S+O(\tau^2)$. The leading matter is stiff, with
$$
 L=\lim_{\tau\downarrow0}\rho/\tau^4=\lim_{\tau\downarrow0}p/\tau^4=|s_1|^2/(4Z).
$$
At equal radius use $k_v(R)^2=T^2-1-R^{-2}+m_R(0)/R^4$. Since $J=O(\tau^3)$, $P=|s_1|^2\tau^2/2+o(\tau^2)$ and $m_R-m_R(0)=O(\tau^3)$, the acceleration equation gives $d(k_v-k)/d\tau=2P+O(\tau^3)$. Hence
$$
 K=\lim_{\tau\downarrow0}(k_v-k)/\tau^3=|s_1|^2/3,\qquad Z=3K/(4L).
$$
The relation eliminates the incident amplitude at fixed finite $Z$. It requires the coherent matter density including its stored energy. It cannot be inferred from a radiation-only record. The limit need not be uniform as $Z$ tends to zero.

The quadratic action closes the energy, pressure and charge bookkeeping. It supplies no irreversible heating channel. A calculation of spectator production on this solution is a probe until the spectator stress and reaction on the trace enter the same balances. Neither the classical storage nor a delay proves plasma formation.

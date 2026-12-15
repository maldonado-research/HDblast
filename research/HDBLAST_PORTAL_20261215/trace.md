# What survives a bare mass and inverse decays?

[Study guide](README.md) · [120 bounds](trace.csv) · [Checks](trace.py) · [Earlier crossing proof](../HDBLAST_SEQUENCE_20261215/proof.md)

**The pseudoscalar model with a bare mass adds a nonnegative term to the dilution inequality.** With the specified two-body reactions, the combined energy in the parent gas and visible radiation stays below **535 parts per million** of nonhidden energy from the first burst through the arc ending just before crossing 65. This includes particles regenerated from the visible bath. The bound holds for the 40 input states, the gapped formation rule and the rate range below.

The two arguments have different scopes. The inequality for dilution needs a kinetic stress law. The numerical limit on early heating also needs upper bounds on production. Neither supplies a microscopic transition to the later resonance model.

## 1. Kinetic stress with a gap

Let $m$ be the field mass, $M$ the reduced Planck mass, $S=\Phi/(\sqrt6 M)$, $y=H/m$, $a'=ya$ and $U=S'$, with prime denoting $d/d(mt)$. Divide densities and pressures by $3M^2m^2$. A Dirac field with real mass $M_\psi$ and a pseudoscalar coupling $ih\Phi\bar\psi\gamma_5\psi$ has

$$
 m_{\rm eff}^2=M_\psi^2+h^2\Phi^2,\qquad
 \frac{E^2}{m^2}=\frac{p^2}{m^2}+\mu^2+\beta^2 S^2,\qquad
 \mu=M_\psi/m,\qquad \beta=\sqrt6 Mh/m .
$$

Here $p$ is physical momentum. Kinetic stress uses the energy and velocity of each on-shell particle. Define $F=\tfrac12\partial_S\rho_\psi$ at fixed physical momenta and occupations. For a sum over physical number densities $dn$ the trace becomes

$$
 \rho_\psi-3p_\psi=2SF+D,\qquad
 2SF=\int\frac{h^2\Phi^2}{E}\frac{dn}{3M^2m^2}\ge0,\qquad
 D=\int\frac{M_\psi^2}{E}\frac{dn}{3M^2m^2}\ge0 .
$$

This separation also works for differing masses and couplings. A scalar Yukawa mass $M_\psi+h\Phi$ would have a cross term of indefinite sign.

Take a quadratic field in an expanding, spatially flat universe, visible radiation with $p_v=\rho_v/3$, and isolated hidden radiation with constant comoving energy $w$. Assume nonnegative densities, local total energy conservation and no extra force on the field. Then

$$
 U'=-S-3yU-F,\qquad
 y^2=r+w/a^4,\qquad r=S^2+U^2+\rho_\psi+\rho_v,\qquad
 y'+2y^2=2S^2-U^2+SF+D/2.
$$

The [previous quantity](../HDBLAST_SEQUENCE_20261215/retention.md) still works. Only $y'$ in its derivative changes, by $D/2$.

$$
 \mathcal J=a^4[y^2+2ySU+(y^2+U^2)S^2-S^4/2],
$$

$$
 \boxed{\frac{\mathcal J'}{a^4}
 =2yS^2(1+S^2-2U^2+SF)+[y(1+S^2)+SU]D.}
$$

The bracket is at least $y-y^2/2$ since $2|SU|\le y^2$. Thus $\mathcal J'\ge0$ when $0<y\le1/\sqrt2$. The Friedmann equations make $y$ nonincreasing. Instantaneous exchanges at $S=0$ preserve $\mathcal J$ when $a,y$ are continuous. No assumption about the sign of the change of occupation is needed.

At a zero $i$, $\mathcal J_i-w=a_i^4r_i$. At any later time, $\mathcal J-w\le a^4r(1+y+y^2)$ by $2|SU|\le r$ and $(y^2+U^2)S^2\le y^2r$. For $B_\nu=(4/7)10.75(10.75/106.75)^{1/3}$, this proves

$$
 \Delta_{\rm flash}(t)=\frac{B_\nu w}{a^4r}
 \le (1+y_i+y_i^2)\,\Delta_{\rm flash}(t_i).
$$

At subsequent zeros the factor can be replaced by one. The ratio refers to **hypothetical full conversion** of the nonhidden energy to visible radiation with the specified entropy convention. This conclusion allows inverse decays, provided all energy transferred to or from the gas is debited or credited elsewhere in the nonhidden sector. Coherent quantum stress, extra dissipative forces, a modified potential and changing hidden energy require separate tests.

## 2. Initial data and conditional early evolution

Use the [first zeros](../HDBLAST_CROSSING_20261215/crossings.csv) with earlier drag $0.30$. Set $a_1=1$, $r_1=u_1^2$, $u_j=|U_j^-|$ and start with no gas or visible radiation. These are imposed initial data. We do not recompute the earlier accelerated era. Take

$$
 N=160,\qquad h^2=8\pi g/N,\qquad g=5.1\times10^{-7},\qquad
 \mu=0.01,\qquad g_*=106.75 .
$$

Here $g$ fixes the coupling by its zero-gap normalization. Assume a gas of independent species. Between isolated crossings the particles free stream with the time-dependent mass above and can decay or be created by the inverse reaction. The visible bath is kept in equilibrium with zero chemical potentials and physical energy density $\pi^2g_*T^4/30$. No other source or scattering of parents is allowed. Take a regular solution without reversal at a crossing. The only changes at a crossing are energy-conserving exchanges between field and parents.

We first bound the fraction $f=(\rho_\psi+\rho_v)/r$ assuming $f\le\epsilon=0.002$, then close this assumption. The [earlier virial and angle estimates](../HDBLAST_SEQUENCE_20261215/proof.md) require only $0\le2SF\le\rho_\psi-3p_\psi$, which holds by section 1. Here is the version needed for births between crossings.

Put $c=3y/2$, $P=-SU$, $L=a^3(r-3yP)$, $\alpha=3\epsilon/[2(1-c_1)]$, $\nu=1-\alpha$. The equations give

$$
 L'=-3y'a^3 P-ya^3(3p_\psi+3SF+\rho_v),\qquad
 0\le3p_\psi+3SF+\rho_v\le3\epsilon r/2.
$$

Using $2|P|\le r$ gives $c'/(1+c)-\alpha y\le L'/L\le-c'/(1-c)$. At an arbitrary birth time $b$ set $x=a/a_b$, $K_b=(1+c_b)/(1-c_b)$. Integrating and converting back to $r$ proves

$$
 K_b^{-1}r_b x^{-\alpha}\le x^3r\le K_b r_b .
$$

If $b$ is zero $j$, then $P_j=0$ improves the factors on the left and right to $1/(1+c_j)$ and $1/(1-c_j)$.

For clarity the time estimates used in the replay are given here. Define

$$
 z_{\max}=\frac{(1+c_1)w}{u_1^2+(1+c_1)w},\qquad
 G=\tfrac12(3-3\epsilon/2-z_{\max}),\qquad
 Y_j=(1/y_1+G t^-_{j-1})^{-1},\qquad \bar c_j=3Y_j/2.
$$

Begin with $t_0^\pm=0$. The angular velocity of $\theta=\operatorname{atan2}(S,U)$ is $1+c\sin(2\theta)+SF/(S^2+U^2)$, and $(1/y)'\ge2G\cos^2\theta$ from the pressure bounds and the maximum hidden fraction $z_{\max}$. Each arc traverses $\pi$ in angle. Bounding the time per unit angle above and below and integrating $\cos^2\theta$ proves $y_j\le Y_j$ by induction and the time bounds

$$
 t^-_j=t^-_{j-1}+\frac{\pi}{1+\bar c_j+\epsilon/[2(1-\epsilon)]},\qquad
 t^+_j=t^+_{j-1}+T_j,\qquad T_j=\frac{\pi}{1-\bar c_j}.
$$

With $p_0=(3+\alpha)/2$, integrating the virial bounds from the first zero gives

$$
 A^-_j=\left(1+\frac{p_0 u_1 t^-_{j-1}}{\sqrt{1+c_1}}\right)^{1/p_0}
 \le a_j,\qquad
 a_{n+1}\le A=\left(1+\tfrac32\sqrt{u_1^2/(1-c_1)+w}\ t_n^+\right)^{2/3}.
$$

For a partial final arc the upper bounds still hold up to the stopping time, using the full angular width as an upper limit.

## 3. A gapped crossing can use the old production ceiling

At zero $j$ set $k_j^2=\beta u_j$, $\kappa=p/(m k_j)$, $z_j=\mu^2/k_j^2$. Assume the positive occupation increase per state obeys

$$
 D_j^+(\kappa)\le\exp[-\pi(\kappa^2+z_j)/d_j],\qquad d_1=1,\quad d_{j>1}=2.
$$

For a linear passage with expansion and collisions ignored during formation, the momentum, bare mass and pseudoscalar terms anticommute. A fixed rotation in each helicity sector gives a two-level crossing with squared transverse gap $p^2+M_\psi^2$. This gives the Gaussian transition rule with $d=1$. The positive change at later crossings can reach the square root of the transition probability by the [projector bound](../HDBLAST_SEQUENCE_20261215/proof.md). This motivates the envelope. The actual nonlinear, colliding field need not satisfy it.

Count every positive increase as an added population. Divide comoving particle energy by $a_j m k_j$. At survival or decay it is bounded by

$$
 \sqrt{\kappa^2+x^2z_j+\frac{\beta r_j}{(1-c_j)u_j}},
$$

using $x^2S^2\le r_j/(1-c_j)$ and $x=a/a_j$ at the time of evaluation. An earlier decay conserves its credited radiation energy in comoving units. For the fraction at evaluation the integral against $4\pi\kappa^2 D_j^+d\kappa$ has prefactor $Nh^2u_j^2/(\pi^3x^4r)$ from the four states per species. The lower bound on $x^4r$ supplies $(1+c_j)x^{-\nu}/r_j$. Keep this power of $x$. Moving $x^{-\nu}u_j^2/r_j$ inside the square root and using $u_j^2\le r_j$ leaves at most

$$
 \sqrt{\kappa^2 + A^{2\alpha} z_j + \frac{\beta v_j}{1-\bar c_j}},\qquad
 v_1=u_1,\qquad v_{j>1}=Y_j .
$$

The Gaussian without the gap has mass $d_j^{3/2}$ and normalized second moment $3d_j/(2\pi)$. Jensen's inequality and

$$
 e^{-2\pi z/d}\left[\frac{3d}{2\pi}+A^{2\alpha}z\right]\le\frac{3d}{2\pi}
 \quad(z\ge0,\ A^{2\alpha}\le3)
$$

give exactly the old per-event ceiling

$$
 R_j=\frac{Nh^2 d_j^{3/2}(1+\bar c_j)}{\pi^3}
 \sqrt{\frac{3d_j}{2\pi}+\frac{\beta v_j}{1-\bar c_j}} .
$$

The inequality follows from $\exp(t)\ge1+t$. In the replay $A^{2\alpha}<1.029$ even at 200 passages. This controls the growing comoving rest energy of a surviving particle.

## 4. Upper bound on inverse production

Let the vacuum rest rate be $\gamma m_{\rm eff}$, with $0\le\gamma\le10^{-4}$. Use an isotropic spin average for decay to one fermion and one boson. Test either massless daughters or masses $m_F=0.2T$, $m_B=0.4T$ in the kinematics. In an open channel multiply the rest rate by

$$
 \sqrt{\lambda}(1+r_F^2-r_B^2),\qquad r_i=m_i/m_{\rm eff},\qquad
 \lambda=[1-(r_F+r_B)^2][1-(r_F-r_B)^2].
$$

A closed channel contributes zero. Thermal masses here affect only the collision kernel. The visible stress is the specified conformal reservoir. Use relativistic time dilation and equilibrium Fermi and Bose factors $f_F(u)=1/(e^u+1)$, $f_B(v)=1/(e^v-1)$ at energies in units of $T$. The inverse gain is proportional to $f_F f_B(1-f_\psi)$, where $f_\psi$ is the parent occupation. Dropping the last factor bounds the gross creation rate. At $T=0$ set the inverse rate to zero.

Write $z=m_{\rm eff}/T$, $q=p/T$, $e_q=\sqrt{q^2+z^2}$. The dimensionless momentum integral multiplying the gross number source is bounded by

$$
 I=z^2\sqrt\lambda(1+r_F^2-r_B^2)
 \int_0^\infty\frac{q^2dq}{e_q}\langle f_F(u)f_B(v)\rangle
 =z^2(1+r_F^2-r_B^2)\int_{\mathcal D} f_F(u)f_B(v)\,du\,dv.
$$

Indeed $u=[e_q(1+r_F^2-r_B^2)+q\sqrt{\lambda}\cos\theta_*]/2$, $v=e_q-u$. The angular average gives $du/(q\sqrt\lambda)$ and $q\,dq/e_q=de_q$. The domain $\mathcal D$ is the set of allowed daughter energies. The invariant mass gives

$$
 z^2\le4uv+(m_B-m_F)^2/T^2 .
$$

This follows by bounding the product of the daughter momentum magnitudes by $uv-m_Fm_B/T^2$ in thermal units. In both models $|m_B-m_F|\le m_{\rm eff}/3$ in the open channel. Thus $u\ge 2z^2/(9v)$ and $1+r_F^2-r_B^2\le1$. Since $f_F(u)\le e^{-u}$,

$$
 I\le\int_0^\infty \frac{z^2e^{-2z^2/(9v)}}{e^v-1}\,dv
 \le\frac{9}{2e}\int_0^\infty\frac{v\,dv}{e^v-1}
 =\frac{9\zeta(2)}{2e}.
$$

The gross physical births per physical volume per unit $mt$ are bounded by $4N\gamma T^4 I/(2\pi^2 m)$. Multiplying by $m$ and dividing by the visible physical energy density gives at most $\gamma\Lambda$ with

$$
 \Lambda=\frac{15(4N)}{\pi^4 g_*}\frac{9\zeta(2)}{2e}.
$$

This estimate is uniform in the bath temperature and parent mass.

## 5. Each inverse birth has already cost the bath energy

A particle created at $b$ by the inverse process subtracts $a_b E_b$ from the comoving radiation budget per particle. Count its contribution to gas plus light at evaluation, or at decay if earlier, **minus that initial cost**. If removed at a crossing, its final credit is zero and the cost remains. This accounting can be applied separately to portions of the distribution. Every negative change removes some previously credited population. Repeated decays and inverse decays conserve the sum at the reaction itself.

At fixed comoving momentum the net increase divided by $a_b m$ is at most

$$
 \sqrt{x^2\mu^2+\beta^2 K_b r_b}\le x\mu+\beta\sqrt{K_b}\, y_b ,
$$

because the momentum part cancels against the initial energy and $x^2S^2\le K_b r_b$. Here $x=a(t)/a_b$ for evaluation time $t$, an upper bound on the ratio at any earlier decay. Divide by $x^4r(t)\ge K_b^{-1}r_b x^\nu$ as in section 2 and use $\rho_{v,b}\le r_b f(b)$. With all time integrals now in units of $mt$, this gives

$$
 f(t)\le\sum_{j:t_j\le t}R_j+
 \gamma\Lambda\int_{t_1}^{t}\left[\beta K_b^{3/2} y_b+\mu A^\alpha K_b\right] f(b)\,db .
$$

Here $t_j$ denotes the actual time of zero $j$ in dimensionless units, so $t_1=0$ and $t_{j-1}^-\le t_j\le t_{j-1}^+$. The integral inequality uses gross birth counts only for the **increase** in comoving energy. Including the original momentum again would double count the initial energy taken from the bath.

Put $\bar K_\ell=(1+\bar c_\ell)/(1-\bar c_\ell)$. Grönwall's inequality applied separately to each step in the source yields

$$
 \boxed{f(t)\le\sum_{j=1}^n R_j e^{\gamma W_{jn}}}
 \quad\text{through the arc ending just before zero }n+1 ,
$$

$$
 W_{jn}=\Lambda\left[
 \beta\left(\ln\frac{A}{A^-_j}
 +\sum_{\ell=j}^n T_\ell Y_\ell(\bar K_\ell^{3/2}-1)\right)
 +\mu A^\alpha\sum_{\ell=j}^n T_\ell \bar K_\ell\right].
$$

This bounds the accumulated coefficient from zero $j$. Use $\int y\,db=\ln(a/a_j)$ for the unweighted part and the arc maxima for the rest. The bound includes no further assumptions about the gas decay time. Each maximum below is rounded up over 40 histories.

| Bursts counted | No inverse, ppm | $\gamma\le10^{-6}$, ppm | $\gamma\le10^{-4}$, ppm | $\Delta_{\rm flash}$ at any time from the next zero |
|---:|---:|---:|---:|---:|
| 36 | 230 | 231 | 379 | 0.099253 |
| 64 | 320 | 322 | 535 | 0.067788 |
| 200 | 620 | 623 | 1,060 | 0.031791 |

All three bounds on the combined gas and light fraction are below $0.002$ for every passage count. If the share first reached that threshold on an arc, this argument up to that point would bound it strictly below the threshold. The crossing estimate uses the incoming state and continuity of $r$ across the impulse, so a jump across the threshold is also excluded. For 64 bursts multiplying the assumed positive formation envelope by three still closes the argument since each $R_j$ scales linearly. The ppm entries themselves use the original envelope.

To reconstruct the last column set $\Delta_1=B_\nu w/u_1^2$. At zero $i=n+1$, the virial estimates give

$$
 d_-=\Delta_1(1-c_1)/A\le\Delta_i\le
 d_+=\Delta_1(1+c_1)/(A^-_i)^\nu,\qquad
 y_i\le Y_*=\sqrt{w(1+B_\nu/d_-)}/(A^-_i)^2 .
$$

Use $d_+(1+Y_*+Y_*^2)$ from section 1. After that zero only the kinetic assumptions of section 1 are needed. The argument does not fix the fraction of the gas that remains in the parent sector at a prescribed later time. The 200-passage result is a stress test of the formation rule. The approximation of isolated linear crossings becomes particularly uncertain as the field slows down.

## 6. Static consistency and replay

The same weak couplings pass the previous [static force test](../HDBLAST_CROSSING_20261215/radiative.md) after adding the gap. For the one-loop vacuum potential replace $h^2\Phi^2$ by $M_\psi^2+h^2\Phi^2$ in the field-dependent mass squared. After division of the derivative by $m^2\Phi$, free mass and quartic counterterms remove affine pieces in $x=\Phi^2/\Phi_e^2$. The magnitude of the nonlinear shape has coefficient and field dependence given by

$$
 \frac{Nh^4\Phi_e^2}{4\pi^2m^2}(x+\xi)\ln(x+\xi),\qquad
 \xi=\frac{\mu^2m^2}{h^2\Phi_e^2}.
$$

The second derivative of the shape is $1/(x+\xi)\le1/x$. The difference of the zero-gap and gapped shapes is convex, so the chord gap can only decrease when the mass is added. On $[0,1]$ the best uniform affine error is half the largest chord gap, at $x+\xi=\exp(s-1)$ for chord slope $s$. The old fourth-moment budget remains sufficient. The replay recovers $\Phi_e^2/m^2$ from the full-interval [budget](../HDBLAST_CROSSING_20261215/cap.csv) and finds a relative force error below 0.009797 after fitting each history separately. The dynamics assume an exactly quadratic field. This static test does not account for time-dependent loop corrections or thermal forces.

Run `python3 -I -B trace.py` to reconstruct the 120 bounds. Add `--write` to regenerate the table. The script compares the derivative identity on a full integer interpolation grid, checks the expansion and gap conditions, and computes the weighted Grönwall sum in two orders. In the table **rate_1em4** denotes the fractional bound at $\gamma=10^{-4}$, with analogous columns for smaller rates. **gap_test** is $A^{2\alpha}$ and **exponent_max** bounds the earliest impulse exponent at the largest rate. **y_max**, **flash_min** and **flash_max** concern the next zero. **flash_later** covers all subsequent times under section 1. Numerical thresholds inherit the uncertainty of the earlier inputs.

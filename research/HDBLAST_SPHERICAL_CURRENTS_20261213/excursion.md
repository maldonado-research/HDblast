# A density bound that survives field reversals

**With both waves coupled to fresh pair production, the combined wave and particle density stays below $10^{-24}$ through $t=.002$ in the normalized two-mode model.** The result holds for both incident signals, both launch resolutions, every split of the magnetic seed and any number of changes in field direction. It uses an integral of the field, so it gives no sharp bound on instantaneous peaks or on the sign of either mode's work.

**The scalar keeps climbing through the control turn times.** In every row below, $u>.118$ from $s=300000$ through $t=.002$. At $t=.002$, $.000209<\phi<.000272$ with the crest at $.0012$. This excludes a turn like that of the [unscreened short wave](https://doi.org/10.5281/zenodo.25140746) during the tested late interval. For the fully charged 3 and 12 calculation, even the general density bound is below $1.44\times10^{-22}$ of the scalar kinetic density during that interval.

A large excursion of the electric impulse costs energy twice over. It requires creating charges along the path and it separates their momenta from their momenta at birth. To reach a specified final impulse, even a path that doubles back has to pass through each intermediate projected value once. Counting only those advances gives a lower energy cost. An independent upper bound follows from the work the scalar can perform over the excursion.

## Scope and results

Use the [archived incident histories and shell model](https://doi.org/10.5281/zenodo.25140746), with a linearly interpolated incident amplitude and no initial particles or reserve. Use $s=\lambda t$, $\alpha=a/a_0$, $d\eta=ds/\alpha$ and primes for $\eta$ derivatives. Let the real mode amplitudes $x,y$ be magnetic and electric, with $|x(0)|^2\le10^{-35}$ and $y(0)=0$. Take the fixed local profile matrix $P$ to satisfy $\langle P^\top P\rangle=I$ under normalized volume average. A finite collection of cells with positive normalized weights works as well. Each cell sees the vector $Py$ and stores its own particles.

Particles receive the local electric impulse after birth. Use momenta multiplied by the sign of the charge so both charge species acquire the same signed impulse. The signed momentum offsets at each birth have mean zero, as for cold injection or a symmetric transverse distribution. Except in the final transport extension, particles remain in their birth region. The main bound omits magnetic deflection. All cases omit scattering, depletion of old cohorts and other energy sources. The local birth law is specified below. This is a theorem for the continuous projected model. It does not enclose numerical errors of a discrete simulation.

The table gives upper bounds for $r=\epsilon Q/\alpha^4$, where $Q$ is scaled comoving wave and particle energy and $\epsilon=2\times10^{-25}$. The band index $N=n_++n_-$ adds the largest positive curl eigenvalue and the largest magnitude of a negative eigenvalue, counting an absent sign as zero. Longitudinal components with zero curl may be included if the same energy and current equations hold. Each row imposes a band upper limit. The last two rows lower the required production rate by a factor $\xi$.

| Profiles | $N$ | $\xi$ | Trial impulse radius divided by 906000 | Density bound |
|---|---:|---:|---:|---:|
| 3 and 12, coincident maxima | 12 | 1 | .0123 | $1.4\times10^{-25}$ |
| 3 and 12, disjoint maxima | 12 | 1 | .0163 | $2.5\times10^{-25}$ |
| Smooth 12 alone | 12 | 1 | .0120 | $1.4\times10^{-25}$ |
| Any normalized set | 12 | 1 | .0323 | $10^{-24}$ |
| Any normalized set | 14 | 1 | .0329 | $1.2\times10^{-24}$ |
| Any normalized set | 24 | 1 | .0350 | $2.3\times10^{-24}$ |
| Any normalized set | 32 | 1 | .0362 | $3.3\times10^{-24}$ |
| Any normalized set | 64 | 1 | .0395 | $7.7\times10^{-24}$ |
| Any normalized set | 1000 | 1 | .061 | $2.9\times10^{-22}$ |
| Any normalized set | 10000 | 1 | .105 | $8.5\times10^{-21}$ |
| Any normalized set | 12 | $10^{-6}$ | 11 | $1.2\times10^{-19}$ |
| Any normalized set | 12 | $10^{-9}$ | 10500 | $1.1\times10^{-13}$ |

The first three rows use the exact spherical average. The more general rows need only normalization. The wide bands and weakened sources test mathematical sensitivity. The use of the local electric source across all these regimes is an assumption.

## A lower cost from advancing impulse records

Write $A'=y$, $A(0)=0$. Fix an observation time $T$ in conformal units and one region. Let $L=|P A(T)|$. The claim for $L=0$ is trivial. Otherwise let $e$ be the unit vector toward this final local impulse. Put $p(\eta)=e\cdot P A(\eta)$, $M(\eta)=\min(L,\max_{0\le z\le\eta}p(z))$. Then $M$ grows from zero to $L$. For absolutely continuous paths its derivative, wherever positive up to null sets, satisfies $p=M$ and $v=p'=M'>0$. In particular $|P y|\ge v$ on the advancing records. Earlier reversals cause no problem.

Count both charges. Require the birth rate per unit $\eta$ on these advances to obey

$$
 \dot C_{\eta}\ \ge\ \xi\kappa |Py|^2
 \exp[-\pi\mu^2\alpha^2/|Py|]-\delta,\qquad
 \kappa=\frac{.303^2}{2\pi^3}>.00147,\qquad \delta=10^{-23}.
$$

Here $\dot C_\eta$ denotes the rate at birth, and $\delta$ allows a small absolute omission in that rate. The unsuppressed local source with $\xi=1$ suffices. More generally this condition is needed for every observation time under test, only at advancing records toward the corresponding endpoint. It follows, for example, from the same floor at every newly visited local impulse. Arbitrary suppression elsewhere is allowed if all energy assumptions still hold. Coherent quantum evolution need not have this property.

The mean comoving energy at $T$ of a cohort born at time $\eta$ is at least $|P(A(T)-A(\eta))|$ by convexity of the relativistic energy and the zero mean of its birth offsets. On the advances this is at least $L-M$. Since $\pi\mu^2\alpha^2<\beta=.258$, the local energy $D_P$ thus obeys

$$
 D_P(T)+\delta T L \ \ge\ \xi\kappa\int (L-M)\,v\,e^{-\beta/v}\,dM .
$$

The measure $dM/L$ has total mass one. Under it $M$ is uniform on $[0,L]$ and $\langle 1/v\rangle_{M}\le T/L$, since $dM/v$ counts time spent advancing. The geometric mean of $L-M$ is $L/\mathrm e$. The geometric mean of $v$ is at least $L/T$ by the arithmetic mean bound on $1/v$. The geometric mean of $\exp(-\beta/v)$ is at least $\exp(-\beta T/L)$. Taking the arithmetic mean of the product gives

$$
 \boxed{\displaystyle D_P(T)\ge
 \frac{\xi\kappa}{\mathrm e T}\,L^3 e^{-\beta T/L}-\delta T L .}
$$

No independence of those three factors is required.

For $k>0$ let $\Phi_k(w)=w^{3/2}\exp(-k/\sqrt w)$ with $\Phi_k(0)=0$. It is increasing and convex, since $\Phi_k'(w)=(3\sqrt w+k)\exp(-k/\sqrt w)/2$ is increasing. Let $T_*=906000>T$ and $D=\langle D_P\rangle$. Jensen's inequality with $\langle L^2\rangle=|A(T)|^2$ gives the general lower bound

$$
 D(T)\ge\frac{\xi\kappa}{\mathrm e T_*}|A(T)|^3
 e^{-\beta T_*/|A(T)|}-\delta T_* |A(T)| .
$$

## The upper work budget

For mode $i$ write $c_i=n_i/(a_0\lambda)$, with signed curl eigenvalue $n_i$. The model uses

$$
 x_i'=c_i y_i,\qquad g=\frac{B\alpha u}{\lambda},\qquad
 Q=\tfrac12(|x|^2+|y|^2)+D,\qquad Q'\le g\,x\cdot y.
$$

The last inequality follows because the same current gives the work lost by the field and gained by particles, including creation work. The particle mass term in this normalization is nonpositive during contraction. Define

$$
 W=x(0)\cdot A+\frac12\sum_i c_i A_i^2 .
$$

Then $W'=x\cdot y$ even when $c_i=0$. As $g(0)=0$, integration by parts gives

$$
 Q(T)-Q(0)\le\int_0^T [W(T)-W(\eta)]\,dg(\eta)
 \le \max(V_+g,V_-g)\,(\max W-\min W).
$$

Indeed the positive and negative variations of $g$ multiply at most $W(T)-\min W$ and $\max W-W(T)$ respectively. The shell bounds below give $\max(V_+g,V_-g)<1.98$ and $|c_i|\le c|n_i|/12$ with $c=5.65\times10^{-9}$.

For the general rows take $U=|A|$. Up to a first hit of $U=R$ the last inequality implies

$$
 Q\le5.01\times10^{-36}+1.98\left[2X_0R+\frac{cN}{24}R^2\right],\qquad
 X_0=3.17\times10^{-18}>|x(0)|.
$$

At a hit with the tabulated $R$, the lower bound for $D$ exceeds this entire upper bound for $Q$, a contradiction. For example, with $N=12$ and $\xi=1$, at $R=.0323T_*$ we would have $D>5.07$ and $Q<4.80$. Thus the upper work budget holds throughout the interval.

## Stronger estimates from the spherical profiles

For the first three rows put $U^2=A_3^2/4+A_{12}^2$, so $|A|\le2U$. The quadratic part of $W$ lies between zero and $cU^2/2$. Use $2X_0(2R)$ for the linear contribution to the range of $W$. At $U=R$ set $p=A_{12}^2/R^2$. In a normalized radial coordinate $t_h\in[0,1]$ uniform in volume, the profile magnitudes are $\sqrt{2t_h}$ and $\sqrt{11}h^5$ with $h=t_h$ or $1-t_h$. The relative phase is uniform. Hence at fixed $t_h$ the phase mean of $L^2/R^2$ is

$$
 w=8(1-p)t_h+11p h^{10}.
$$

By angular Jensen the positive term in the volume lower bound is at least

$$
 \frac{\xi\kappa R^3}{\mathrm e T_*}
 \int_0^1\Phi_{\beta T_*/R}(w)\,dt_h .
$$

Use $2\delta T_* R$ for the maximum rate omission. To cover all $p$, [the checker](excursion.py) splits the integral into 512 equal bins. It lowers both nonnegative profile squares to their bin minima. In each bin it takes a tangent to $\Phi$ at a rational square near the value for $p=.54$ or $.53$, or $p=1$ for the pure case. The resulting affine lower bounds are summed before taking the smaller endpoint in $p$. For the pure mode only $p=1$ is needed. The exponential shared by each tangent's two coefficients is rounded downward. Where that raises a negative tangent value, the result is still nonpositive and thus below $\Phi$. This calculation uses the spatial profiles themselves and allows either sign of the modal amplitudes.

## Verifying the shell assumptions

Use dots for proper time $t$ derivatives here. The [arithmetic checker](excursion.py) adapts the interval propagation of the [previous two-region field bound](https://doi.org/10.5281/zenodo.25140746). The physics used here is the same shell energy balance, scalar equation and junction condition. The field bound in that earlier calculation is unnecessary.

Temporarily impose $-.03<H<0$, $|u|<.168$, $|\phi|<.0004$ and $r<2\times10^{-13}$ by continuity. Then $\alpha>.9999$, $4.69<a<4.71$, $\eta<T_*$ and $V\ge0$. With total excitation density $E=V+u^2/2+r$, incident amplitude $j$, reflected flux $P_r=(j-b_s u)^2$ and trace $0\le\mathcal T\le r$, the balance is

$$
 \dot E=j^2-P_r-H(3u^2+4r-\mathcal T).
$$

The checker bounds $\int_0^{.002}j^2dt<.01313$ directly from the stored knots. Since $3u^2+4r-\mathcal T\le6E$, the running maximum of $E+\int P_r dt$ is below $(2\times10^{-60}+.01313)/(1-.18\times.002)<.0132$. Thus $|u|<.168$, $|\phi|<.0004$ and $|g|<1.87$.

The residual $\Delta=H^2+a^{-2}-E(2+E)-m_g/a^4$ has zero derivative in the shell equations. Use zero initial residual or the stored mass, for which $|\Delta|<10^{-12}$. Eliminating the gap mass gives

$$
 \dot H=-a^{-2}-2H^2+2E(2+E)+2\Delta
 -(1+E)(3u^2+4r-\mathcal T)-j^2-P_r .
$$

The upper bound $\dot H<.009$ and $H(0)<-.000045$ keep $H$ negative. The lower bound follows from $\int(j^2+P_r)dt<.0264$, $H(0)>-.000046$ and the preceding boxes. Thus $H>-.03$.

Finally, $|G|=|\epsilon B x\cdot y|/\alpha^4\le B r$. In the equation for $\dot u$ the terms $-3Hu-G$ therefore lie in $[-.02,.02]$. Enclose $2b_sj-b_s^2u-V_\phi$ on each incident segment by interval arithmetic, using that $b_s$ decreases with $|\phi|$ and $V_\phi$ increases in the stated box. The checker treats the archived binary64 inputs as exact. It rounds outward at spacing $10^{-18}$ and verifies bounds on the fractional power in $b_s$ by integer tenth powers. Starting from the speed box, four passes narrow the speed and position ranges using integrated slopes over all partial segment durations, then advance the endpoints. This also covers any partial segment up to a hypothetical first exit. Summing the upper bounds for $\max(0,-\dot u)+.006$ and multiplying by $B/\lambda$ yields $V_-g<.102$, since $|Hu|<.006$. Hence $V_+g=g(T)+V_-g<1.98$.

Every row gives $r<2\times10^{-13}$ using its own work budget, closing the bootstrap. On each partial segment that can intersect $s\ge300000$ the speed enclosure has lower endpoint above $.118$. On any segment that can contain $t=.002$, the position enclosure lies inside $(.000209,.000272)$. These checks use the same wide bootstrap box for every row. Since the scalar kinetic density is $u^2/2$, the quoted late density ratio follows directly. The checker uses $\mathrm e<2.72$ and $e^{-z}\ge(1-z/2^{20})^{2^{20}}$ for $0\le z<2^{20}$ with integer rounding down at each squaring. Run after preparing the four inputs.

    python -I -B excursion.py

This bound can coexist with large sensitivity of individual mode amplitudes to omitted currents. It gives no theorem for a neutral direction or an unbounded spectrum. It also gives no evidence that the plasma thermalizes or that an incident pulse of the assumed form exists.

## How small can the response be?

Suppose the local response matrix, still fixed in time, instead obeys

$$
 10^{-6} I\preceq \langle P^\top P\rangle\preceq I .
$$

For example, two equal regions with rows $(1,\pm .001)$ see a short-mode amplitude reduced by a factor of one thousand. The source, electric impulse and current projection must change together, using $Py$ in the local force and $P^\top$ in the weighted return current. The wave energy retains its original normalization.

With $N\le12$ and $\xi=1$, take $R=11000T_*$. At a first hit of $|A|=R$ we have $.001R\le\langle L^2\rangle^{1/2}\le R$. Use $.001R$ in the increasing positive term of the general cost bound and $R$ in the rate omission. The cost again exceeds the upper work budget. This gives $r<1.2\times10^{-13}$ and the same late speed bound. It separates one regime of provably sufficient weak response from the exactly neutral limit. It does not locate a critical response strength.

## What if particles travel on the sphere?

For the **two explicit spherical profiles 3 and 12 only**, allow collisionless motion on the unit three-sphere and the corresponding magnetic force. For either placement of the maxima, the combined density then satisfies **$r<1.2\times10^{-24}$** and the same late speed bound holds. This is a conditional bound for a transported extension. It does not assume that the numerical runs with fixed regions approximate the transported currents.

Assume the same two-mode field, full fresh rate floor ($\xi=1$), total shell equations and global projected work identity. The current now uses the particles' actual positions. Each particle follows a causal path $q$ with $|q'|\le1/(a_0\lambda)$. In a parallel frame along that path the signed comoving momentum receives electric force $P(q)y$ and a magnetic force perpendicular to momentum of norm at most $|P(q)x|$. For a physical magnetic field represented by $-P(q)x$ this second term is the physical velocity crossed with $-P(q)x$. There are no other forces, no loss of particles and no additional dynamical field modes. The bound uses only the size of the magnetic force, so it also covers omitting that term. It does not provide the charge continuity or longitudinal fields needed to close the full Maxwell problem.

For $z=(z_1,z_2)$ on the unit sphere the profiles are $\operatorname{Re}[\sqrt{j+1}\,z_k^j\theta]$, with $\theta=z_1 dz_2-z_2 dz_1$, $j=1,10$ and $k$ the chosen coordinate. The magnitude is at most $\sqrt{j+1}$. On a unit tangent, differentiating the polynomial costs at most $j\sqrt{j+1}$. The real one-form $\operatorname{Re}(a\theta)$ with constant $a$ is dual to $\bar a(-\bar z_2,\bar z_1)$, whose ambient derivative has norm $|a|$ on a unit vector. Tangential projection cannot increase it. Thus the covariant derivative of the profile has norm at most $(j+1)^{3/2}$. Summing squared column bounds gives

$$
 \|P\|\le\sqrt{13}<3.61,\qquad
 \|\nabla_v P\|\le\sqrt{2^3+11^3}\,|v|<37|v|\quad (v\ne0).
$$

Suppose $|A|$ first hits $R=.035T_*$ at time $T$. For a particle born at $b$ write $P_b=P(q(b))$ and compare all vectors in its parallel frame based at birth. Integration by parts gives

$$
 \int_b^T P(q)y\,d\eta-P_b[A(T)-A(b)]
 =\int_b^T \frac{dP(q)}{d\eta}[A(T)-A(\eta)]\,d\eta .
$$

The right side has norm at most $2R\,37T_* /(a_0\lambda)<.032R$. The magnetic impulse has norm at most $3.61T_*(X_0+cR)<.019R$. These are pathwise estimates, including paths that depend on birth momentum. They control the momentum error through the **net impulse excursion**, even if the unintegrated field has many large oscillations.

Average over cohorts grouped by original birth time and position, with the normalized volume measure at birth and comoving number weights. All particles are retained, so no change of variables to their final positions is needed. For each fixed birth position define the same record $M$ of the projected local impulse as above. The production floor concerns this position’s field history $P_b A$, independently of the path taken after birth. On its advancing part the mean energy at observation is at least $L-M-.052R$, using the zero mean of the signed birth offsets in that common birth frame. Stop the record at $L_{\rm eff}=(L-.052R)_+$ instead of $L$. The geometric mean argument applies with this shorter distance and the original direction. By the triangle inequality,

$$
 .948R\le\langle L_{\rm eff}^2\rangle^{1/2}\le R .
$$

The resulting volume cost exceeds $6.8$ whereas the work budget is below $5.63$. This excludes the impulse hit and closes the shell bound. It leaves the individual signs of the modal work undetermined.

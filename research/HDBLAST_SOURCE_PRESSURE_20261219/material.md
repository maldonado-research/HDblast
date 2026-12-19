# Can the emitting material produce a delayed excess?

[Overview](README.md) · [Reproduce](material.py) · [Spherical background](../HDBLAST_LATE_RECEPTION_20261219/radial.md) · [Earlier exposure](../HDBLAST_LATE_RECEPTION_20261219/exposure.md)

**A density-only material with the usual sound-speed bound cannot do it.** Once a stationary source emits at the maximum allowed by the dominant energy condition, any such material continues at that limit as it loses mass. A pressure controller or an additional internal variable changes the problem. In the example below, reproducing a 5.68% increase in mean flux requires a pressure deficit at least about 38.5% of the initial surface density at first return, even when arbitrarily rapid switching is allowed.

## Pressure and memory

Keep the two identical gaps, fixed radius $e=1.8$ of each emitter, complete absorption and wall dynamics of the [spherical comparison](../HDBLAST_LATE_RECEPTION_20261219/radial.md). The source clock is $u$ and the receiver age is $t$. All histories saturate through $u_*=0.504909407\ldots$, received at $s=2.23774287\ldots$. Write $A=\sqrt{1+e^2}$, $g=3A/e-e/A$, $b=A-2e\Sigma$, $\mu=e^2(A^2-b^2)$. With $L$ the mass-loss limit in retarded time and $\alpha$ the emitted fraction, the junction gives
$$
 J(\Sigma)=\Sigma(g-8\Sigma),\qquad
 h(\Sigma)=\frac{eJ(\Sigma)}{3b}=\frac{L}{12e^2 b^3},\qquad
 D=\Sigma-p_e=(1-\alpha)h,\qquad 0\le D\le h .
$$
In source proper time,
$$
 \frac{d\Sigma}{du}=-\alpha J=-J+\frac{3b}{e}D\le0.
$$
The last identity accounts for the change of mass while pressure is varied.

Assume a single-valued material law $p_e=P(\Sigma)$ with $0\le P'\le1$, as for an ideal causal barotropic surface fluid in units with light speed one. Equivalently for the argument, use the corresponding secant bounds. The function $\Sigma-P(\Sigma)$ is nondecreasing in density. The density falls or stays constant. Therefore $D$ cannot increase with time. At saturation $D=0$, so the energy condition forces $D=0$ forever within this family. This conclusion needs only the upper slope bound. A strict upper bound below one would be incompatible with a continued discharging solution from saturation.

For a material with internal variables, assume an absolutely continuous history and write
$$
 p_e'=c_f^2\Sigma'+q,\qquad 0\le c_f^2\le1 ,
$$
where primes now denote source-time derivatives and $c_f^2$ is the density derivative at fixed internal state. The term $q$ collects the remaining changes of pressure at fixed density. Starting at saturation,
$$
 D'=(1-c_f^2)\Sigma'-q,\qquad
 D(u)\le\int_{u_*}^u (-q(v))_+\,dv .
$$
Thus a passive density law, or any internal evolution with $q\ge0$, cannot generate a delayed excess from this preparation. The integral measures pressure variation. It is not a conversion efficiency or an energy expenditure. The frozen slope alone does not guarantee stability or causality for a full multivariable theory.

## A sharp bound with a limited pressure deficit

Choose an exposure $s<t_1<t_2<\infty$. Let $Q$ be total incident flux per area, $a=1/z$ receiver radius, and $I_d=\int_{t_1}^{t_2}a^d Q\,dt$ for $0\le d\le4$. Suppose the actual deficit $D$ is at most $D_0$ on every ray reaching the receiver between $s$ and $t_1$. **The supremum of the exposure uses the constant deficit $\min(D_0,h_*)$ throughout preparation, then zero deficit throughout the window.** Here $h_*=h(\Sigma_*)$ at the common start. The same bound applies if the integral of $(-q)_+$ through preparation is limited to $D_0$.

Constant $D<h_*$ is feasible. The scalar evolution equation approaches the first zero of $J-3bD/e$ from above without crossing it, by uniqueness. At $D=h_*$ the layer stays at its initial density and emits nothing. Switching pressure abruptly is an idealization. For the class allowing freely specified internal motion, set $p_e=\Sigma-D$ so the frozen derivative is one. For any fixed deficit below $h_*$, replace the switches by narrow continuous ramps and let their durations tend to zero. The finite-interval solutions converge by continuous dependence, and the integrated negative part of $q$ is just the rise in $D$. There is positive clearance from $h$ along each fixed finite constant-deficit segment below the limit. Approach $h_*$ from below if needed. This proves sharpness for this specified mathematical class. The construction prescribes the internal state and makes no claim of a microscopic realization.

### Why the order comparison still works

The [earlier exposure proof](../HDBLAST_LATE_RECEPTION_20261219/exposure.md) permits replacing the fraction throughout the exposure by one, increasing $I_d$ for fixed preparation. Comparing the preparations takes more care. Ordering deficits does not directly order fractions, since $h$ evolves.

Use $y=\log a$, $x=9/8+\mathscr R+H$, $k=z/x$, $\eta=-\int_\mu^8 dm/L(m)$ and $H=d\log a/dt$ as in the [earlier bounds](../HDBLAST_LATE_RECEPTION_20261219/bounds.md). Then $d\mu/d\eta=L$ and $d\eta/dt=-k\alpha$. For a nonnegative prescribed deficit request $D_i(t)$ use $\alpha_i=\max(0,1-D_i/h_i)$, which clips an excessive request to zero power. For $D_2\ge D_1$ up to opening, followed by zero requests in both histories, the system in $(y,x,\eta)$ remains cooperative. The derivatives of $-k\alpha$ with respect to $y,x$ at fixed $\eta$ are nonnegative, and increasing the request increases this right side. The other two equations are unchanged. Thus
$$
 r=y_2-y_1\ge0,\qquad p=x_2-x_1\ge0,\qquad m=\eta_2-\eta_1\ge0 .
$$
The [late mass and clock bounds](../HDBLAST_LATE_RECEPTION_20261219/concavity.md) imply
$$
 0<\frac{d\log h}{d\eta}=L_\mu+\frac{3L}{2e^2 b^2}<4.5,\qquad
 \int_s^\infty k_1\,dt<0.183.
$$
Clipping preserves $\alpha_2-\alpha_1\le\log(h_2/h_1)\le4.5m$ since at fixed request the fraction is 1-Lipschitz in $\log h$. Consequently $\dot m=k_1\alpha_1-k_2\alpha_2\ge-4.5 k_1m$, where a dot denotes wall time. The running maximum of $m$ through any age is bounded by $\exp(4.5\cdot0.183)m$ at that age. Applying the [radial estimate](../HDBLAST_LATE_RECEPTION_20261219/radial.md) for $r+p$ with this running maximum in its integral yields
$$
 r+p\le0.00105\sup m\le0.0024m,\qquad
 \log\frac{a_2^d Q_{2,\mathrm{cap}}}{a_1^d Q_{1,\mathrm{cap}}}
 \ge0.25m-(5-d)r-2p/1.588\ge0.238m .
$$
This proves the comparison after opening. It is strict if the larger request first lowers emission for positive duration. In particular, the optimum increases strictly with $D_0$ through $h_*$. Ordered requests and the same conclusion also apply when the larger request varies in time.

## What the earlier example would require

Use $t_1=3.671418026706$, $t_2=t_1+1$ and $d=0$. Compare with the uninterrupted history. The row marked by an asterisk matches the earlier mean gain for a rate limit of two on the **arriving fraction per wall time**. It does so with different switches and no rate constraint.

| Preparation deficit | Fraction of $h_*$ | Mean flux ratio | Closing density ratio |
|---:|---:|---:|---:|
| 0 | 0 | 1 | 1 |
| 0.01584040 | 0.25 | 1.027444 | 0.949274 |
| 0.03168080 | 0.50 | 1.048508 | 0.899818 |
| 0.03957851* | 0.624645 | 1.056824 | 0.875627 |
| 0.04752120 | 0.75 | 1.063821 | 0.851608 |
| 0.06336160 | 1 | 1.073962 | 0.804622 |

The common start has $\Sigma_*\simeq0.10278215$. Matching or exceeding the target therefore requires a peak deficit and an integrated downward fixed-density pressure variation at least about $0.38507\Sigma_*$ under the stated assumptions. The bound concerns the preparation interval only.

## An independent test of an absolute pressure-rate limit

Now impose $|p_e'|\le P$ in source time. This is distinct from a bound on $q$. The saturated start requires $P\ge J(\Sigma_*)\simeq0.178375$ on the right, since $p_e\le\Sigma$ with initial equality. At equal wall ages the uninterrupted solution has the largest $b$ and $k$ by the earlier fraction comparison. Its emitter label $u_1(t)$ therefore bounds any $u(t)$ from above, since $du/dt=bk$. In this example $u_1(t_1)\simeq0.65$.

A first necessary rate bound is $P\ge D_{\rm peak}/[u_1(t_1)-u_*]$. To include the mass loss, let $S_D(v)$ be the constant-deficit trajectory at elapsed emitter time $v$. At the peak $D$ of the actual deficit, the actual density is bounded above by $S_D(v)$ by scalar comparison. Thus $Pv\ge D+\Sigma_*-S_D(v)$. The mean loss $(\Sigma_*-S_D(v))/v$ decreases with $v$ since $J_\Sigma=g-16\Sigma>0$ on the late interval. Also $0\le\partial_D S_D(v)\le3Av/e<1$ for $0\le v\le0.146$ by differentiating its equation. For the target above this improves the necessary rate estimate from 0.27278 to 0.33424.

**A stronger test retains the whole ramp.** At emitter elapsed time $v$ one has $p_e\ge\Sigma_*-Pv$. Define an auxiliary density $S(0)=\Sigma_*$ by
$$
 \frac{dS}{dv}=-\max\left(0,J(S)-\frac{3(A-2eS)}{e}\,[S-\Sigma_*+Pv]\right),
 \qquad D_{\rm aux}(v)=S(v)-\Sigma_*+Pv .
$$
Actual density cannot exceed $S$ at equal elapsed source time by scalar comparison with the pressure lower bound and nonnegative luminosity. The auxiliary deficit is nondecreasing, since $J(S)\le J(\Sigma_*)\le P$ whenever $0\le S\le\Sigma_*$, and it begins at zero. After shutoff this formal deficit may exceed the physical range. Hence in wall time
$$
 D(t)\le D_{\rm aux}\big(u_1(t)-u_*\big) .
$$
Use this last expression as the larger, clipped request in the comparison above. Allow an instantaneous return to full power at opening. The resulting integral is an upper bound on any admissible exposure. The saturated clock and the abrupt restart both relax the physical requirements.

| $P$ | Upper estimate for mean flux ratio |
|---:|---:|
| 0.18 | 1.001639 |
| 0.40 | 1.033121 |
| 0.50 | 1.044380 |
| 0.70 | 1.056428 |
| 0.75 | 1.058102 |
| 1.00 | 1.063313 |

The upper estimate increases with $P$ by the scalar comparison and ordered requests. It reaches 1.05682426 near $P=0.71101$. This supplies a **necessary rate estimate** even with free restart. A physically continuous trajectory can require a substantially faster rate. The table cannot establish attainability.

## Verification

Run $\texttt{python3 -IB material.py}$ with the standard library. The program checks the numerical margins of the order argument with rational arithmetic and integrates on the receiver clock. The constant-deficit solutions are independently checked against the exact Riccati evolution $\Sigma'=8\Sigma^2-(g+6D)\Sigma+3AD/e$ in emitter time. The radiation balance includes work, $\Delta(zY)=\int z\,dY-\int H zY\,dt$ for $Y=a^4\mathscr R$. The pressure-ramp check integrates three histories together. Increasing the number of preparation steps from 384 to 768 changes the estimated threshold by about $2\times10^{-7}$. The comparison proofs are analytic within the stated geometry. The table values and inversions use floating-point integration without certified error enclosures.

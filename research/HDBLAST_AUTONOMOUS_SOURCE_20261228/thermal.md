# What a thermal source must export

[Arithmetic](thermal.py) · [Thermal stiff material](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md) · [Scalar launch](../HDBLAST_FIRST_RECOIL_20261227/nonlinear/README.md) · [Channel convention](../HDBLAST_THERMAL_ROUTING_20261227/entropy/README.md)

**A coherent wave can carry the right power while leaving too much entropy at the source.** The earlier two-component thermal material cannot drive the controlled index-3 scalar alone through the end of the ramp. A separate test through age 0.52 applies even if the pressure history changes. Both tests depend on what the source is made of.

## A bound from the shell alone

At fixed radius $e=1.8$ use the [same energy history](../HDBLAST_FIRST_RECOIL_20261227/force.md) and proper age $u$. Take a stiff thermal component $U$ with zero chemical potentials, an entropy-free work store $V$ of pressure $-V$, and no other stores. Thus $U=\Sigma-V$, $U'=-J-V'$. The [thermal normalization](../HDBLAST_CAUSAL_STEERING_20261226/source.md) sets $T_*=10^6$, $U_*=0.10278215$, $T/T_*=\sqrt{U/U_*}$. In these units $T_* S=2\sqrt{U_*U}$. The net entropy export per area on any interval satisfies
$$
 H_{ab}=T_*\int_a^b j_S\,du\ \ge\ 2\sqrt{U_*}\left(\sqrt{U(a)}-\sqrt{U(b)}\right).
$$
This follows by integrating $S'+j_S\ge0$. Dissipation tightens the requirement. A pulse in a prescribed pure coherent state carries zero entropy in this description. Thermalization downstream cannot erase an earlier local entropy deficit.

* **Any continuation to 0.52.** With an initially empty exterior the junction sets $V_i=eJ_0(0)/(6b_i)\simeq0.04283427$ and $U_i\simeq0.15949568$. If the only output has zero entropy, $U$ cannot decrease. Even granting complete access to the initial work above the $5\times10^{-6}$ reserve, the equality $\Sigma=U_i+5\times10^{-6}$ is reached between 0.2646070225 and 0.2646070226. This is an upper limit on duration. By 0.52 the prescribed loss is below 0.093225 and $H_{0,0.52}>0.044284$ is required. This endpoint bound also permits an initially empty internal radiation store $B$ if it is entropy-free, since $U=\Sigma-V-B\le\Sigma-V$. For entropy-bearing storage add $T_*\Delta S_{\rm store}$ to the left side and account for its energy and pressure.
* **The index-3 ramp alone.** With $B=0$ and the [controlled pressure](../HDBLAST_FIRST_RECOIL_20261227/nonlinear/README.md), take $a=0.096$, $b=0.1$, $d=b-a$, $z=5(3.142)d$. The work bound at $b$ gives $V(b)>9\times10^{-6}$. The estimates $W\le3.55u^2$, $|L|\ge1.10 W$, $K<0.226$ and $0.189<J_0<0.20$ give
$$
 V(a)\le0.226\left[0.20z^2+\tfrac12(8/e^2-1.10^2)(3.55a^2)^2\right]<0.000331 .
$$
Since $1-w\le[5\pi(b-u)]^2$, the energy emitted exceeds $0.189d(1-z^2/3)$ and is below $0.20d$. Substitution gives $H_{ab}>0.000316$. Earlier heating gives no credit against this local requirement.

## A conditional energy cost even for active devices

Grant one-way independent bosonic output ports with continuous normal frequencies in the earlier spectral normalization, allowing arbitrary quantum states and **one family of $n^2$ channels at each index**, even the monopole. Assume the continuum mode count applies locally in time and emitted energy $E=\Sigma(a)-\Sigma(b)$ is the total outgoing energy, with no incident energy or entropy. This is a separate channel model. A finite pulse with memory, repeated crossings or extra species needs its own count.

Subtract the mean field by a unitary displacement. Entropy stays fixed and energy falls to $E_f$, the energy of fluctuations above vacuum. For any trial temperature $\theta T_*$ put $x=\omega/(\theta T_*)$, $D=e\theta T_*$, $I_j=j!\zeta(j+1)$. Gibbs' inequality and subadditivity bound the entropy that can leave locally by the sum of marginal output entropies. Using $\ell(x)=-\log(1-e^{-x})$ gives
$$
 \theta H_{ab}\le E_f+(b-a)\frac{3\cdot800\theta^5}{I_4 D^3}
 \int_0^\infty \ell(x)\sum_{\sqrt{n^2-1}\le Dx}n^2\,dx .
$$
The count is at most $(Dx+2)^3/3$, by $n\le Dx+1$ and comparison with an integral. Since $\int_0^\infty x^j\ell(x)\,dx=I_{j+1}/(j+1)$, the additive term per unit time is at most
$$
 800\theta^5\left[\tfrac14+(2I_3/D+6I_2/D^2+8I_1/D^3)/I_4\right].
$$

Alternatively, grant $N$ individual channels at **all** positive frequencies, dropping every propagation threshold. The additive term per unit time is then bounded by $cN\theta^2$ with $c=2400 I_1/[I_4(e T_*)^3]$. Maximizing $\theta H_{ab}-(b-a)cN\theta^2$ and granting $E_f\le E$ requires $N\ge H_{ab}^2/[4c(b-a)E]$ when $H_{ab}>0$.

| Source interval | Trial $\theta$ for full spectrum | Minimum required $E_f/E$ exceeds | Individual channels required exceed |
|---|---:|---:|---:|
| 0 to 0.52 | 0.096 | 3.65% | $3.71\times10^{14}$ |
| 0.096 to 0.1 with index-3 stress | 0.094 | 2.97% | $2.87\times10^{14}$ |

These are separate necessary bounds. Channel counts include multiplicity and differ from counts of distinct angular indices. Fluctuation energy includes any incoherent or squeezed contribution. Supplying it changes the available coherent power and generally changes the stress. A full implementation must recompute both. A nonthermal stiff field can have low entropy throughout, so the thermal obstruction does not apply to it.

Run **python3 -IB thermal.py**. The script brackets square roots on a $10^{-16}$ grid, bounds the exponential remainder by a geometric series and uses the integral test for each zeta tail after 64 terms. The inequalities use rational arithmetic before conversion for display.

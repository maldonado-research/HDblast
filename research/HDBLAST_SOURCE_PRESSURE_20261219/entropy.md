# A second constraint from the entropy of the source

[Overview](README.md) · [Material comparison](material.md) · [Pressure optimum](value.md) · [Calculation](entropy.py) · [Independent check](thermal_check.py)

**Can one material reach the pressure and exposure limits together?** In an illustrative two-component source, the pressure-optimal history at the earlier target would require a complete shutoff. A finite bound on the entropy carried per unit of emitted energy forbids it. Even a weaker bound that allows this ratio to diverge as the source goes dark can exclude the optimal ramp.

This is a conditional test of the source. The outgoing Vaidya stress fixes an energy current and a momentum current. It supplies no entropy current. A thermal emitter, a coherent field and a thermalized receiver are separate physical assumptions.

## An explicit material model

Use the stationary spherical junction, the preparation and the exposure in [the study](README.md). Primes mean derivatives in emitter proper time. Per unit proper area of **one** emitter, introduce

* a thermal stiff component with energy density and pressure both equal to $U$, positive temperature $T$, entropy density $S$ and zero chemical potentials
* an internal component of density $V\ge0$, pressure $-V$ and negligible entropy.

Assume internal conversion at fixed area with no other energy, work or entropy channel. All states are absolutely continuous, with $V_*=0$ at first return. The thermal relations $dU=T\,dS$, $TS=2U$ imply $S=\kappa\sqrt U$, $T=2\sqrt U/\kappa$ with constant $\kappa>0$. Thus
$$
 \Sigma=U+V,\qquad p_e=\Sigma-2V,\qquad
 J=-\Sigma'=f(\Sigma)-6bV/e,\qquad
 f(\Sigma)=\Sigma(g-8\Sigma),\quad g=3A/e-e/A .
$$
Here $b=A-2e\Sigma$, $e=1.8$, $A=\sqrt{1+e^2}$. Require $0\le2V\le h=ef/(3b)$ by the junction. The density derivative of pressure at fixed $V$ is one. These equations leave the conversion dynamics open. They do not by themselves define a causal or stable field theory.

If $j_S$ is the outgoing entropy flux in the source rest frame, local entropy balance gives
$$
 S'+j_S\ge0\qquad\Longleftrightarrow\qquad V'\le Tj_S-J .
$$
Assigning the escaping pulse zero entropy would already be inconsistent with this saturated thermal start, since $V$ would have to decrease from zero. A source with a coherent initial state needs a different analysis.

## Why finite entropy per energy matters

Suppose $Tj_S\le C J$ for finite $C\ge1$. This includes the alternative $T_*j_S\le C J$, since $T\le T_*$. It requires zero entropy flux at zero energy flux. Then
$$
 V'\le(C-1)J,\qquad
 J'=-(g-16\Sigma+12V)J-6bV'/e
 \ge-[g+12V+6b(C-1)/e]J .
$$
The bracket is uniformly bounded on the visible interval. Since $J_*>0$, an exponential lower bound gives $J>0$ at all finite times, uniformly for fixed $C$. This rules out every exact shutoff for this model. It also rules out replaying the earlier fraction-limited schedule.

### Why a shutoff is required by the pressure optimum here

For the example window, **every pressure-only maximizer at $P\ge1.2$ includes a dark interval of positive duration.** The [equality case](value.md) and [interior result](interior.md) require a descent, a turn and a rising contact strictly after opening. Write $D=2V=\Sigma-p_e$ for the pressure deficit, which can also be defined without the thermal model. Always $D\le h\le h_*<0.064$ and $J\le f_*<0.179$. On the descending ramp $D'=P-J$ and on the ascending ramp $D'=-P-J$. Without a dark interval their combined source duration would be less than
$$
 0.064/(1.2-0.179)+0.064/1.2<0.117 .
$$
Yet even opening is more than 0.1275 source units after the cut. Indeed the [clock bounds](cost.md) imply $s<2.34$, $t_1-s>1.27$, $z(s)>0.133$, $H<0.516$, $x<1.641$ after the cut. Integrate $du/dt=bz/x$ with $b>1.689$ and $z\ge0.133\exp[-0.516(t-s)]$.

For each fixed finite pair of limits in this range, even the joint supremum lies strictly below the pressure-only maximum if the admissible set is nonempty. Otherwise take a maximizing sequence on the common wall interval through closing. The pressures have a common Lipschitz bound there since $|\dot p_e|\le Pbk$. A uniformly convergent subsequence gives uniformly convergent states by continuous dependence. The limit still obeys the pressure constraint, by passing to its integrated inequality on each interval. It retains the uniform positive lower bound on $J$, contradicting the dark interval. The same argument works for pressure bounds converging to a finite limit. In particular, **the separate minimum rate near 1.22039 cannot suffice for any fixed finite entropy allowance in this model**. The rate is a numerical inversion. The implication for a pressure optimum at or above 1.2 is analytical.

## Two quantitative entropy tests with the pressure rate relaxed

Let $q=\Sigma_*-\Sigma$ denote emitted energy per source area after return. To isolate the entropy cost, allow arbitrarily rapid pressure changes. Consider two different bounds with dimensionless constant $C$, one at a time.

| Bound | Maximum allowed $V$ at loss $q$, denoted $F(q)$ | Range used for inversion |
|---|---|---|
| $T j_S\le C J$ | $(C-1)q$ | 1 to 4.2 |
| $T_* j_S\le C J$ | $(C-1)q-C^2q^2/(4\Sigma_*)$ | 4.5 to 4.54 |

The first follows by integrating $V'$. For the second, $S\ge S_*-Cq/T_*$. The right side stays positive in preparation, so squaring and using $S/S_*=\sqrt{1-(q+V)/\Sigma_*}$ gives the result. For smaller allowances use inclusion of feasible sets.

**Sharp comparison for the displayed ranges.** During preparation take $V=F(q)$ and at opening return to $V=0$ for full power. This gives a supremum. The first segment attains equality of the local entropy constraint with the indicated maximal current. Since $J$ stays positive it never crosses the emission floor. The abrupt fall of $V$ is a limiting construction. A sufficiently fast continuous decline at opening satisfies the entropy inequality and restores full power, with vanishing effect on the finite exposure as its duration tends to zero. On the subsequent full segment even the second bound permits $Tj_S\ge J$ since $C\sqrt{\Sigma/\Sigma_*}>1$ throughout. No finite pressure rate is imposed in this construction.

To prove the comparison use the [ordered variables](material.md) $(y,x,\eta)=(\log a,x,-\xi)$, $k=z/x$. For the limiting preparation define the fraction
$$
 \alpha_F(\eta)=\max\{0,1-2F(q)/h\}.
$$
Every feasible fraction is at least this at its **own** state. The off-diagonal derivatives of the closed system remain nonnegative since $\alpha_F$ depends only on $\eta$. Thus its solution (subscript 2) dominates the physical preparation (subscript 1) in all three variables by differential comparison. After opening permit both histories full power, which can only raise the competing integral by [the exposure comparison](../HDBLAST_LATE_RECEPTION_20261219/exposure.md). This relaxation need not itself satisfy the competing material law.

Here are explicit margins for this window, checked in [entropy.py](entropy.py).

1. Before return, $H^2\le17/64-z^2+10z^4$ by the [background bound](../HDBLAST_CAUSAL_REPLY_20261218/order.md). From the [first-light](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) inverse radius between 0.405 and 0.406 down to 0.316, $H<0.62$. From there through return $H<0.516$. Integrating $-\dot z/z=H$ gives $s>0.39+1.61=2$, so $t_1-s<1.672$. Thus $\int_s^{t_1} k\,dt<0.094$ using the envelope in [the reduction](reduction.md).
2. Hence $\mu>4.48-12(0.094)$, $b^2<3.206$, $q/\Sigma_*<0.28$ up to opening. In both inversion ranges $0\le F'(q)\le3.54$ and $1-Cq/(2\Sigma_*)>0$.
3. Write $m=\eta_2-\eta_1\ge0$. Since $\Sigma_\eta/h=3b^2/e$ and $(\log h)_\eta<4.5$, the upward slope of the clipped fraction in $\eta$ is bounded by $D_0=4.5+6(3.206)(3.54)/e$. Thus $\dot m\ge-D_0 k_1 m$ through preparation. Afterwards $m$ is nondecreasing. The running maximum of $m$ is below or equal to $54m$ since $\exp(0.094D_0)<54$.
4. The estimate for $y_2-y_1+x_2-x_1$ in the reduction can use $0.0007$ times this running maximum, since $0.134^4/[0.497(1-2.63\cdot0.134^2/(2\cdot0.497))]<0.0007$. The log ratio of the weighted caps in the window is consequently at least $(0.25-5\cdot0.0007\cdot54)m>0.055m$ for $m>0$. This proves the claimed upper bound. It increases strictly with the allowance in each indicated range since a larger allowance strictly lowers the feedback fraction at common states with positive loss and power.

| Limiting preparation | Required $C$ for mean ratio 1.05682426 | Fraction just before opening | Closing density ratio |
|---|---:|---:|---:|
| Bound using current temperature | 4.137968 | 0.06766 | 0.875789 |
| Bound using initial temperature | 4.533039 | 0.08086 | 0.875782 |

The same comparison at $C=2$ in the first prescription gives a maximum gain of about 3.29% for the [ideal thermal channel test](channels.md).

These are numerical thresholds for the supremum. The higher value in the second row reflects cooling. The two prescriptions assign different maximum entropy currents to the same instantaneous state. Neither row is a measurement or a realizable microscopic specification. [The source-time check](thermal_check.py) evolves entropy directly. [The wall-time calculation](entropy.py) substitutes the two bounds and checks the entropy balance and elapsed time by quadrature. The estimated thresholds agree within $10^{-9}$.

[What if the entropy per energy diverges near zero power?](channels.md)

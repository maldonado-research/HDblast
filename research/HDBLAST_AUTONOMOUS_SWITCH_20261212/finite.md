# Does an internal echo arrive in time to matter?

**A finite line of length 0.57 suffices for all seven tested turns with the wave load**, subject to the conditions below. The point is that the donor can lose causal contact with the receiver before the echo returns. We do not assume the line has infinite capacity to absorb signals for all time.

Use the [fixed material length and donor clock](line.md) with wave speed one and an initially empty, perfectly reflecting channel. Let $s_i=2Z_f/3$ be the first possible emission into the channel. If $D$ is the donor event on the comparison cut, $s_D-s_i<0.011$ for either cut. The first internal return cannot reach the donor endpoint before $s_i+2L$. The outgoing ray emitted at $D$ reaches the receiver at $T$. The receiver has seen the last direct ray by then. We assume spherical symmetry, a pressureless donor, regular continuation through the comparisons, nonnegative radial null energy and no new external sources. We use the prescribed radial propagation law, excluding faster paths through other sectors.

## Comparison using only the cut

Require a closed switch, a receiver state in [region I or II](cost.md) and donor data at $D$ satisfying

$$
4.69<R_D<4.7,\qquad 0.55<-v_D<0.85,\qquad \mu_D>9.4 .
$$

Here $\mu_D$ is the **exterior donor mass parameter** in the gap. Use the [trapping comparison](../HDBLAST_RETURN_FEEDBACK_20261212/post/README.md) up to the first possible contact, trapping or returning echo. We may first extend the equations without an echo and then check that no earlier echo could invalidate this extension.

On the receiver up to the first turn $B$, the region bounds give $e<0.02$, $-0.0143\le H\le0$ and $|\dot a|<0.068$. The mass is nondecreasing. Dropping losses and maximizing the geometrical term at the largest radius gives

$$
\dot H\le 4.7^{-2}-2(9.42)4.7^{-4}<0.006661.
$$

Thus $\tau_B-\tau_T>0.013/0.006661>1.95$. In the advanced coordinate $\mathcal V$ labeling ingoing rays, $d\tau/d\mathcal V=a(1+e-H)<4.7(1.035)$. Consequently $\mathcal V_B-\mathcal V_T>0.400$.

After switch closure and before any echo, only ingoing radiation remains behind the comparison cut. Put $c^2=R_D^2+v_D^2$ and $h_D=\sqrt{(\sqrt{1+4\mu_D}-1)/2}$. While outside a marginally trapped sphere the donor obeys $dv/ds\le -R$. Hence $v<0$, $v^2\ge c^2-R^2$ and $dR/d\mathcal V\le -2(c^2-R^2)$. At common exterior radius and lapse $f>0$, $w\mapsto w(\sqrt{f+w^2}-w)$ is increasing. The donor recedes faster than the receiver at any attempted first contact. Between $\mathcal V_D$ and $\mathcal V_T$ the comparison cut itself separates them.

Nondecreasing mass forces trapping by radius $h_D$ at the latest. Write $h$ for the crossing event. Since $4.69<c<4.8$, $R_D/c<0.994$ and $h_D>1.6$, integrating gives

$$
\mathcal V_h-\mathcal V_D\le
\frac{\operatorname{atanh}(R_D/c)-\operatorname{atanh}(h_D/c)}{2c}
<0.31,\qquad
s_h-s_D\le\arccos(h_D/c)-\arccos(R_D/c)<1.129.
$$

The proper-time estimate uses $\arcsin x\ge x$ for $x\ge0$ and $1-\cos x\le x^2/2$. Therefore $\mathcal V_h<\mathcal V_B$ and $s_h-s_i<1.140$. A round trip of $2L\ge1.14$ cannot return before trapping.

On the outgoing radial frontier from the marginal sphere the initial radial derivative is zero. Along an affinely parametrized radial generator the [null focusing equation](../HDBLAST_RETURN_FEEDBACK_20261212/donor.md) gives $d^2\rho/d\lambda^2=-2\rho T_{kk}\le0$. The frontier cannot increase its radius to meet the exterior receiver. At trapping $R_h<4.7$ and the mass on that slice is at most the receiver mass at the turn, below 9.48 in II or 9.57 in I, so $R_h<1.7$ while the receiver stays above 4.56. Later signals cannot overtake the frontier. This uses the undisturbed exterior up to the first possible signal. It does not require a purely ingoing metric behind a reflected wave, or identify a global event horizon.

## Numerical checks

[finite.py](finite.py) applies the cut conditions to the [fine histories](line-8192.json). The same rational receiver neighborhoods as in [cost.py](cost.py) pass. The supplied donor states remain numerical. The code also evolves the post-pulse equations separately and records the slightly sharper per-case sufficient thresholds $(s_D-s_i+\mathrm{proper\ limit})/2$ in [finite.json](finite.json). The largest is about 0.551892. Using 0.57 permits the rounded bounds above. Shorter lines may also work. Actual material dimensions, propagation times, stress and losses would need physical justification.

For a different question, [the angle comparison](line.md) excludes all echoes on the regular pressureless donor branch at $L=1.08$, without using a receiver turn. Neither argument assumes that the shell has acquired a temperature.

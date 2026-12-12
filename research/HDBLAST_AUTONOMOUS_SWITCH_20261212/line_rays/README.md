# An internal wave changes the outcome of the switch

At $K_0=.002$ and positive sign, the [resistive controller](../rays/) leaves its operating range on the open side at $s=.01130720$. With the [internal wave](../line.md) the controller instead recovers and closes at $s=.01157158$. The launch angle, initial energy, taper and incoming sign rule are the same. The histories of incident and returned waves can differ once the switch moves.

In the internal-wave calculation the speed crosses zero at $s=.00761771$ and again at $.00892828$. The position falls from $.00699477$ to $.00688480$. That keeps it above the open edge at $.00554181$. The extra force from the internal displacement does about $+.00079917$ work on the switch by the comparison cut. The total work on the switch is still negative, about $-.00121634$. The extra term is included in that total. Subtracting it at fixed trajectory would miss the response of both the donor and the receiver.

The [double-null solver](check.py) uses $f=-1.134765625$ and no incoming wave on the internal line. Here is the finer mesh. Energy in the line is the field named `heat` in [results.json](results.json). It remains in the modeled internal wave.

| $K_0$ | Sign | End $s/Z_f$ | Status at end | Event time $s$ | Energy in line | Work from internal coupling |
| ---: | ---: | ---: | --- | ---: | ---: | ---: |
| .002 | + | 1.75 | Closed | .01157158 | .00480124 | +.00079917 |
| .001 | + | 1.25 | Open exit | .00866223 | .00131484 | −.00074284 |
| .001 | − | 1.25 | Closed | .00885786 | .00206264 | +.00019187 |
| .003 | + | 1.25 | In transition | — | .00472410 | +.00085885 |
| .003 | − | 1.25 | Closed | .00844998 | .00197747 | +.00015978 |

A closed switch has crossed the upper edge with positive speed. An open exit means the controller has passed back through the lower edge with negative speed. The status `in_transition` corresponds to `pending` in the outgoing solver. No assumption of permanent closure is made for the last two types of state. Even after closure the zero-input condition on the internal line matters. An incoming internal wave would be transmitted to the gap.

## Resolving the change of coupling

The [two families of rays](../rays/) evolve as in the resistive comparison. At the donor we integrate the internal displacement $Y$ and include the derivative of the coupling both in the outgoing signal and in the controller acceleration. If $d=(Z_f-Z)/\Delta$, $\Delta=Z_f/3$ and $G=1+3d+6d^2$, then for $0<d<1$

$$
1-h=(1-d)^3G,\qquad \kappa_Z=
\frac{30d^2\sqrt{(1-d)/G}}{\Delta(1+h)^{3/2}}.
$$

This form avoids division by $\kappa$ near the open edge. On the plateaus the derivative vanishes. The first traversal begins at $Y=0$. During a return to the open edge, $Y$ can already be nonzero. The term $\kappa_ZY$ can then approach zero as the square root of the remaining distance.

For the observed open exit we place a moving grid node there and shorten the neighboring intervals within its echo window. The solver estimates the exit anew on every iteration. It checks the final node positions against the next iteration. On the finer mesh the spacing just before exit is about $3.4\times10^{-6}$ in donor time. The moving surfaces use separate adaptive DOP853 steps. On the positive-sign $K_0=.001$ case, a second software environment failed to settle the moving grid with the original integration tolerances. Both meshes for this case now use relative tolerance $3\times10^{-13}$ and absolute tolerance $2\times10^{-16}$. The change shifted the open exit by less than $3\times10^{-14}$ on the original system. The echo grid controls characteristic propagation and interpolation.

On the second system the $K_0=.003$ positive-sign case also exhibited small oscillations in the last iterate. If the echo iteration fails to converge at the default ODE tolerances, the script reports this and restarts from the launch once at the tighter settings. The convergence requirements on the fields, clocks and signed amplitude stay the same. A second failure stops the calculation. Other errors propagate directly.

## Checks on force and signed signal

Writing $F=(h_ZD+\kappa_ZY)w$ for the force, we evolve the absolute impulse and compare it with the total variation of speed,

$$
\int |F|\,ds=2K_0\sum_i |V(s_{i+1})-V(s_i)|.
$$

The sum uses the endpoints of the active interval and intervening force sign changes. The solver locates these with a bracketed root finder, using two sampling grids with 512 and 2,048 subintervals clustered near the endpoints. This checks a force integral that a cancellation between opposite impulses could hide in a signed sum. Closely spaced roots could still escape both searches. The additional identity

$$
\int_0^s(U-S)\,ds'=hD+\kappa Y-D(0)
$$

tests the sign convention independently of the power balance.

Run `python -I -B check.py --research ../.. --output /tmp/line-rays.json` here. The default uses 64 and 128 cells per echo window. There are eight windows for the shorter comparisons and nine for the longer one. The only imported study code provides launch preparation and quadrature from the [earlier ray solver](../../HDBLAST_RETURN_FEEDBACK_20261212/rays/check.py).

For the five archived cases the two bracket grids gave identical absolute impulse estimates in floating-point arithmetic. Tiny force zeros at the transition endpoints can depend on rounding. Only the resulting impulse comparison is archived. The largest discrepancy with the integrated absolute impulse was below $6\times10^{-13}$, and the largest signed area residual was below $2.5\times10^{-12}$. Doubling the echo mesh changed absolute impulses and edge crossing times by less than $7.5\times10^{-9}$ each. The largest discrepancy between the two reconstructions of the mass on the physical strip fell from below $8.7\times10^{-6}$ to below $5.2\times10^{-7}$. These are consistency checks on finite calculations.

All five cases matched the status and reversal count in the [outgoing solver at 8,192 steps](../line-8192.json). The maximum differences between those results and the finer double-null mesh were below $1.2\times10^{-8}$ for edge crossings and $2.1\times10^{-8}$ for absolute impulse. These checks test the specified constitutive law. They do not select the physical load of a cosmological emitter.

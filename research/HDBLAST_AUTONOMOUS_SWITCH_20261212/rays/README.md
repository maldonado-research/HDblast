# The switch can turn back twice before closing

This [double-null simulation](check.py) checks the resistive load on the lower exploratory preparation, $f=-1.134765625$. Each row starts with the same total energy per donor. Funding the controller costs $K_0$ from the inert reserve. The taper starts at $Z_i=2Z_f/3$, with $Z_f=4\pi/\omega$. The comparison clock $s$ measures donor proper time.

| $K_0$ | Sign | End $s/Z_f$ | Reversals | Outcome | Event time $s$ | Final speed | Heat by end |
| ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| .01 | − | 1.25 | 0 | Closed | .00836221 | .955694 | .00212831 |
| .01 | + | 1.25 | 0 | Closed | .00882257 | .709462 | .00742516 |
| .001 | − | 1.25 | 0 | Closed | .00935001 | .458107 | .00230226 |
| .001 | + | 1.25 | 1 | Open exit | .00832390 | −1.246374 | .00108506 |
| .0003 | − | 1.25 | 1 | Open exit | .00915170 | −1.446280 | .00169273 |
| .003 | + | 1.25 | 2 | In transition | — | .329964 | .00474940 |
| .003 | + | 1.75 | 2 | Closed | .01349613 | .250090 | .00556535 |
| .002 | + | 1.75 | 1 | Open exit | .01130720 | −.313120 | .00251165 |

At $K_0=.003$ and positive sign, the controller briefly travels backward between $s=.00788076$ and $.00881050$. Its position falls from about $.00711859$ to $.00711297$, a drop of just $.00000562$. It stays inside the transition region and resumes forward motion. Looking only at the first reversal would misclassify this case.

At $K_0=.002$ the positive-sign controller instead crosses back below $Z_i$ with negative speed. Below that edge $h=1$, $h_Z=0$ and the controller coasts away from the switch. It cannot return under this law. This is a qualitative point of disagreement with the [internal wave calculation](../line_rays/). An open exit precludes using the equations for a pulse that has ended. It does not by itself decide the receiver's fate.

## What was checked

The [earlier double-null scheme](../../HDBLAST_COHERENT_RETURN_20261212/rays/) uses two proper clocks to label the outgoing and returning rays. It evaluates the donor's signed input from the amplitude at the return ray's actual departure and the rate of change of that departure time with donor time. We now integrate the [autonomous equations](../mechanics.md) on that grid. We import only launch preparation and quadrature from the [passive ray solver](../../HDBLAST_RETURN_FEEDBACK_20261212/rays/check.py). This check reads no outputs from the outgoing solver.

The donor equation for its proper energy is $E'=U^2-S^2$. The independently integrated modes $x$, switch speed $V$ and heat $H_L$ must give

$$
E=E_0/2-K_0+\|x\|^2+K_0V^2+H_L.
$$

Additional checks compare power integrated separately into the modes and the switch against their changes of energy. We locate edge crossings and speed zeros with adaptive DOP853 event detection. After either exit we check the coasting position against uniform motion. After forward closure we also compare the extra heat with subsequent received energy.

In [results.json](results.json), `energy` is the initial switch budget and `E` is the complete donor energy at the comparison time. The switch variable `speed` is dimensionless in the specified mechanical model. It is an internal velocity, unrelated to the donor's speed through the gap. The status `in_transition` means the outgoing solver's `pending`. The fields `heat_to_closure` and `closure_excess` are null if closure has not occurred. The latter measures $V_{\rm field}(\phi)+u^2/2-.01272$ when the last direct ray reaches the receiver. The field `excess` measures the same quantity on the later comparison cut. The integral `switch_norm2` accumulates $h_Z^2D^2/\gamma$ with the continuous value zero on the plateaus. It stops changing after either exit, even when heat continues to grow.

## Conditional bound after the delayed closure

The following argument is only for the $K_0=.003$, positive-sign calculation at $1.75Z_f$. The two meshes satisfy the following premises at the end of the calculation. Let $t=0$ there on the receiver's clock. Write $A=.01272$, $d=.0012$, $X=V_{\rm field}+u^2/2$, $e=X+r$ and $q=d-\phi$.

$$
4.698<a_0<4.70,\quad -.015<H_0<-.013,\quad .00114<\phi_0<d,\quad
0<u_0<.0105,\quad r_0\ge0,\quad e_0<.0132,\quad X_0-A<-2.7\times10^{-5}.
$$

Assume regular continuation and the shell constraint. Until the field stops, reaches the crest or $t=.007$, take $4.69\le a\le4.70$ and $-.02\le H\le0$ provisionally. The decreasing coupling obeys $b^2<.02$. Since $\dot e=-H(3u^2+4r)-b^2u^2$ and radiation stays nonnegative, $e\le.0132(4.70/4.69)^6<.0135$. The [local acceleration](../../HDBLAST_RETURN_FEEDBACK_20261212/rays/edge.md)

$$
\dot H=-a^{-2}+2e(2+e)-2H^2-(1+e)(3u^2+4r)-b^2u^2
$$

then lies between $-.14$ and $.06$, using $3u^2+4r\le6e$. Neither $H$ limit can be reached, and $a\ge4.698\exp(-.02\cdot.007)>4.69$. This proves the provisional bounds on the interval.

The field loses energy because $\dot X=-(1+3H+b^2)u^2$. For the cubic potential,

$$
2.7\times10^{-5}< A-X \le A-V_{\rm field}
=A(q/d)^2(3-2q/d)\le26500q^2.
$$

Hence $q>.000031$ and $V_{\rm field}'=6A\phi q/d^3>50000q>1.55$. During ascent $\dot u=-(1+3H+b^2)u-V_{\rm field}'<-1.55$, so the first reversal must occur before $.0105/1.55<.0068$ on this clock. The argument does not classify a later attempt.

## Reproduction and convergence

Run `python -I -B check.py --research ../.. --output /tmp/switch-rays.json` from this folder. The default uses 64 and 128 cells per window between successive echo fronts. This gives 512 and 1,024 intervals in each null direction at the usual cutoff, and 576 and 1,152 at the extended cutoff. Each extended run starts again from the common launch.

Across all eight comparisons, doubling the mesh changed each listed closure or open-exit time by less than $4.5\times10^{-9}$, the heat by less than $1.4\times10^{-9}$ and the cut energy excess by less than $2.4\times10^{-12}$. Reconstructing the mass along both families of rays gave a maximum discrepancy below $3.4\times10^{-6}$ on the coarse mesh and $1.4\times10^{-7}$ on the fine mesh. The corresponding fine-grid radius discrepancy was below $2.3\times10^{-11}$. The [outgoing run](../4096.json) at 4,096 steps agreed on the status and number of reversals in all eight comparisons. Its closure and open-exit times differed from the fine double-null values by less than $1.2\times10^{-7}$. These are numerical checks. The proof above takes the stated last-ray bounds as assumptions.

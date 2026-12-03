# What does the old radius cutoff mean?

The code removed a stopping rule at wall radius $a=1.6$. We checked the equations on both sides of that radius. An exact empty-shell solution gives independent predictions for where two different surfaces meet a horizon. The energized calculation reaches a limitation in its description of matter when the scalar returns to the narrow drive region. Results for those runs below use the last accepted state **before** re-entry. [Live solver](../live/) · [Numerical audit](results.json)

## One-sided light expansions and the mass

In a smooth bulk copy let $x$ increase from the shell into the collar, $r$ be the areal radius, $n$ the lapse and $u=r_t/n$. The two future radial null directions $n^{-1}\partial_t\pm\partial_x$ change the area of a round three-sphere in proportion to

$$
 \theta_{\pm}=3(u\pm r_x)/r,\qquad
 F=r_x^2-u^2=1+r^2-\mu/r^2,\qquad
 \theta_+\theta_-=-9F/r^2 .
$$

Here $\mu$ is the five-dimensional local mass parameter in AdS units. When $F>0$ one family expands and the other contracts. When $F=0$ one expansion vanishes. The sign of $u$ then distinguishes future from past marginality. The audit evaluates both expansions at the *same radial node* where $F$ is smallest. At the wall, $u=aH$ and the one-sided junction derivative is $r_x=-a(1+\rho)$. Combining these identities with the mass gives the closed-wall Friedmann equation

$$
 H^2+a^{-2}=\rho(2+\rho)+\mu/a^4.
$$

The reported wall expansions are limits inside one smooth copy. In a reflection-symmetric thin-wall construction the two normals that leave the wall into the respective retained copies both carry the inward derivative. Mapping a zero of the one-sided expansion requires no global conclusion about an event horizon. [Null-expansion references](../literature.md)

The mass also gives a test that uses the radial field stress. Set $E=I+O$, $Z=I-O$, and let $B$ be the bulk magnetic field. Differentiating $\mu=r^2(1+r^2+u^2-r_x^2)$ and inserting the radial constraints gives

$$
 \partial_x\mu=2r^3\{r_x(E^2+Z^2+B^2)-2uEZ\}.
$$

On the retained orientation with $r_x<0$ and $F>0$ one has $|u|<-r_x$. The inequality $2|EZ|\le E^2+Z^2$ then gives $\partial_x\mu\le0$. The sampled tube mass can be compared with the wall mass even when there are both incoming and returning waves. The sign of the mass determines whether a run stays inside the inherited positive-mass branch. Local energy conditions refer to stress and require their own check. We also check the bulk mass minimum, the matter density $\rho$, the wall null-energy combination $\rho+p$, and the dominant-energy margin $1+\rho-|p-1|$ including the unit wall tension. This local audit covers only the simulated collar and shell. The emitter's own five-dimensional gravitational junction is outside the parent model.

## Exact empty-shell crossing

With zero fields the equations have constant $\mu=4$, vanishing matter density and pressure and $a(0)=2$. On the contracting branch wall proper time $t$ gives

$$
 a^2=4-t^2,\qquad H=-t/a^2,\qquad
 R_4=0,\qquad K_4=24\,(4/a^4)^2 .
$$

In the vacuum collar $u_x=0$ and $(r^2)_{xx}=4r^2+2(1+u^2)$. The one-sided junction at $x=0$ fixes both initial conditions. The exact radius and lapse are

$$
 r^2=a^2 e^{-2x}+\frac{4}{a^2}\sinh^2 x,\qquad
 n=\frac{a}{r}\left(e^{-2x}-\frac{4}{a^4}\sinh^2 x\right).
$$

The wall reaches $a=1.6$ at $t=1.2$. The first marginal sphere in the collar is at the tube, where $x=0.002$ and $r_h^2=(\sqrt{17}-1)/2$. Substituting $r_h$ in the exact radial solution gives **$t=1.559550804923$** with wall radius $1.252118719157$. The numerical crossing bracket is $[1.559546666669,1.559560000002]$. At its right endpoint the tube's two expansions are negative and its lapse remains positive. The wall itself would reach $r_h$ at $t=1.561552812809$ in the analytic vacuum solution. Across the full run the numerical wall and tube radii differ from the exact values by less than $3\times10^{-12}$.

For this vacuum spacetime the static metric function is $f=1+r^2-4/r^2$. The five-dimensional Kretschmann invariant $f''{}^2+6(f'/r)^2+12[(1-f)/r^2]^2=40+72\mu^2/r^8$ is about $233.743$ at the crossing. The marginal sphere has finite curvature. An empty wall exhibits it without any energetic source.

## Inside the matter model's interval

On every energized mesh $H$ remains negative from $a=1.6$ through the last recorded state before re-entry. The table gives the expansions at the node attaining the smallest $F$ on its last valid slice.

| Radial grid | Wall time | Wall radius | $H$ | Minimum $F$ | $\theta_+$ | $\theta_-$ |
|---|---:|---:|---:|---:|---:|---:|
| Doubled | 4.593672 | 1.379718 | −0.148608 | 2.421709 | −3.867565 | +2.973902 |
| Quadrupled | 4.518612 | 1.340391 | −0.192817 | 2.280438 | −4.016632 | +2.857102 |
| Quadrupled, half time step | 4.518612 | 1.340392 | −0.192816 | 2.280440 | −4.016630 | +2.857103 |
| Eightfold | 4.518942 | 1.340920 | −0.191986 | 2.282492 | −4.013907 | +2.859358 |

Thus both signs of light expansion remain present as the scalar returns to its drive. On the complete sampled energized trajectories the minimum lapse exceeds 0.99781 and the minimum local mass exceeds 0.09723. The tube mass exceeds the wall mass by at most $1.9\times10^{-14}$ on untrapped slices, consistent with rounding error. The sampled null and tension-inclusive dominant-energy margins are nonnegative. The largest wall Friedmann residual is $1.30\times10^{-11}$.

The audit integrates the wall equations again in wall proper time, using the recorded radius, stresses and wave amplitudes. The normal bulk pressure at the wall is $P_n=I^2+O^2-B^2/2$ and the net flux is $J=I^2-O^2$. The equations checked are

$$
 \dot\rho=2J-3H(\rho+p),\qquad
 \dot\mu=-4a^4[P_nH+J(1+\rho)],\qquad
 \ddot a/a=(1+\rho)(1-2\rho-3p)-1-\mu/a^4-2P_n.
$$

We compare the integrated histories of $\rho$, $\mu$ and $\dot a$ with the live solve. The machine-readable results report both full-record errors, including high-frequency radiation during launch, and the errors when restarted at the first sample below $a=1.6$. Across the four energized grids the post-cutoff differences stay below $3.43\times10^{-6}$ in mass, $2.30\times10^{-7}$ in density, and $1.34\times10^{-6}$ in wall velocity. We independently reconstruct the wall curvature scalars $R_4=6[\ddot a/a+H^2+a^{-2}]$ and $K_4=12[(\ddot a/a)^2+(H^2+a^{-2})^2]$. These characterize the intrinsic geometry of the shell. Resolving a bulk curvature singularity in the presence of matter would require additional bulk information.

Across the four energized trajectories the averaged parent retains constant mass, $|H|/m<2.54\times10^{-14}$, and its reconstructed action varies by less than $3.0\times10^{-16}$ relative, within rounding error. A small $|H|/m$ compares the geometric timescale with the oscillator period. A second passage through the drive requires the oscillator phase discarded by averaging. The reported wall and tube masses, curvature scalars, null expansions and energy conditions permit separate checks on geometry and on this use of matter averaging. [Audit code](check.py) · [Live event brackets](../live/results.json)

From the study directory, after rebuilding the live traces, run

```sh
python -I -B validity/check.py --live live/results.json --traces /tmp/hd-contracting-traces \
  --output /tmp/hd-contracting-validity.json
```

# Driving a field from its minimum

[Overview](README.md) · [Bounds](ceiling.md) · [Independent integration](audit.md) · [Long radiation interval](tail.md) · [Scale test](scan.md)

The shell is **already expanding** when the pulse arrives. We ask if it could cross the curvature barrier, accelerate for a long time and then become radiation dominated. This construction does not supply initial spacetime, create the shell or resolve a past singularity.

## What changed

In the [previous expansion study](https://doi.org/10.5281/zenodo.25856282) the nonconstant energy times area scale $R^2 E$ could never rise for $p\ge-\rho/3$ and $P\ge0$. The [new bound](ceiling.md) allows pressure as low as $-\rho$ during preparation. Even that freedom leaves too much permanent vacuum energy at the reference tension $B=9/8$. For the dynamical example we set $B=1$ exactly, the critical tension in these units. This cancels the constant term. It is an assumed tuning, with no proposed mechanism here.

We give the shell a scalar with an ordinary positive kinetic term and a smooth symmetric plateau potential. The initial scalar energy is zero. We specify a force during a short incident pulse. All later changes follow from the same potential and the same damping rate. In particular we never switch equations at a crest, a selected number of e-folds or a radiation threshold.

## Equations and normalization

Use the [junction conventions](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_SHELL_TIMING_20261218/timing.md) of two identical interiors, a closed unit three-sphere of physical radius $R$ in AdS units, proper time $t$, $N=\log(R/2)$, $H=\dot N$, $k=R^{-2}$ and $u=m/R^4$. Both faces receive the same current. Density units absorb the junction coupling. Start at $R=2$, $m=8$ per face, $H=1/2$, $\phi=v=r=0$. Here $r$ is surface radiation with $p_r=r/3$ and $v=\dot\phi$. Set

$$
 U=D\tanh^2(\phi/f),\qquad \rho=\tfrac12 v^2+U+r,\qquad
 p=\tfrac12 v^2-U+r/3,\qquad \sigma=1+\rho.
$$

With $s=t/\delta$, let $j=30(A/\delta)s^2(1-s)^2$ on $0\le s\le1$ and zero outside. Thus $\int j\,dt=A$. **The impulse is not the incident energy.** The absorbed power depends on the response $v$. Assume radial null incidence with current and normal pressure $J=P=jv/2$ per face. Evolve

$$
\begin{aligned}
 \dot v&=j-(3H+\Gamma)v-U_\phi,&
 \dot r&=\Gamma v^2-4Hr,\\
 \dot m&=-2R^4(\sigma+H)jv,&
 \dot H&=k-2u-\sigma(3v^2+4r)-jv .
\end{aligned}
$$

Damping transfers scalar energy to radiation. Summing gives $\dot\rho=jv-3H(\rho+p)$, with $\rho+p=v^2+4r/3\ge0$. The equations preserve $H^2+k=E=u+2\rho+\rho^2$. Indeed $\dot E=-H[4u+2\sigma(3v^2+4r)+2jv]$. The $HP$ contribution to the mass loss is essential. The fraction of gravitational mass spent cannot be called an efficiency for making heat.

### Can such an incoming history be specified?

On an expanding segment with $m\ge0$, positive force work makes the mass nonincreasing. To check the work sign, write $I(t)=\int_0^t j\,dt$. Up to a possible first return of $v$ to zero, $0\le v\le I$ and $0\le\phi(t)\le t I(t)$. Also $H\le\sqrt{E(0)}=1/\sqrt2$, $0\le U_\phi\le(2D/f^2)\phi$. Integrating the force equation therefore gives

$$
 v(t)\ge I(t)\big[1-(3/\sqrt2+\Gamma)t-Dt^2/f^2\big].
$$

The bracket remains positive until shutoff for every driven case tabulated here. The solution starts with positive $v$ for $A>0$ by its leading cubic term. Thus work has the correct sign throughout the physical pulse. At $A=0.58$ the demanded mass becomes negative before shutoff and we reject the history.

For a local bulk realization, use outgoing Vaidya coordinates in each interior, with line element $-F\,dw^2-2\,dw\,dR+R^2d\Omega_3^2$ and $F=1+R^2-m(w)/R^2$. Outgoing in the interior means traveling toward the outer shell. On the wall $F/R^2=1+k-u>0$ and the induced metric gives $\dot w=1/[R(\sigma+H)]>0$. Thus the computed mass history defines a single-valued profile $m(w)$ with $dm/dw=-2R^5(\sigma+H)^2jv\le0$. It describes positive outgoing null energy at the wall. It is an inverse construction. An emitter that produces this profile, an interior completion and a local coupling that converts all the flux into coherent work have yet to be derived. It does not propagate the particles in the prior pair-decay example into this model.

## What the trajectory does

Take $D=0.10$, $f=\delta=\Gamma=0.05$, $A=0.552$. The pulse ends at $t=0.05$ with $\phi=0.01339$, $v=0.52152$, $\rho=0.14311$, $m=0.54657$ per side. This spends about 93.17% of the mass. The pulse itself decelerates the shell. After shutoff the moving field climbs the plateau. At its first turn $\phi/f\simeq5.49$ and $U$ is close to $0.10$. Its small downhill force allows a long period of acceleration, followed by rapid descent and oscillatory transfer to radiation.

Count only the first continuous interval with $\ddot R/R=H^2+\dot H>0$ after the pulse. At $A=0$, $R^2=8-(2-t)^2$ reaches maximum size at $t=2$. With the other parameters fixed the [sweep](sweep.csv) gives

| Impulse | Accelerating e-folds | Remaining mass per face |
|---:|---:|---:|
| 0.520 | 1.0704 | 1.3840 |
| 0.540 | 14.0209 | 0.8664 |
| 0.550 | 50.4994 | 0.6004 |
| 0.55140 | 59.9723 | 0.5627 |
| 0.55141 | 60.0456 | 0.5625 |
| 0.552 | 64.5260 | 0.5466 |
| 0.553 | 72.8506 | 0.5196 |

A 1% increase in $f$ at fixed reference impulse cuts the duration to 58.31 e-folds. Lowering $f$ by 1% raises it to 71.56. This sensitivity has a simple origin. Far on the plateau $U_\phi\simeq(8D/f)e^{-2\phi/f}$. If $H$ is nearly constant and inertia is negligible during descent, integrating $(3H+\Gamma)v\simeq-U_\phi$ gives a contribution to $N$ proportional to $e^{2\phi/f}$. This approximation fails at the turn itself and during exit. The table uses the full equations.

The [independent solver](audit.md) checks the onset, first turn, exit and later oscillations. The [tail bound](tail.md) shows what follows from a small neighborhood of the late state. The [ruler](ruler.md) tests the much stronger hypothesis that a radiation density can be converted to a thermal scale and a spectrum.

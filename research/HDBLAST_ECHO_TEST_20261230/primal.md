# Free and held echoes in the centered solution

The same local tide can be checked by tracing two separate reflections through the centered SUPPLY gap. With proper launch distances 1/64 and 1/128 for the free mirror, each paired with a held mirror two thirds as far away, all six extrapolated estimates exceed the matched local particle ceiling. The calculation assumes access to the gap, freely chosen mirror supports, instantaneous reflection and independent length calibration. It uses no particle spacetime.

## Recovering the radial geometry

[extract.py](extract.py) reruns the last converged bulk pass using the input oscillator table saved by SUPPLY. Its spacing is set by the **preceding** iteration's trigger time. An extra diagnostic in the archived solver snapshots 49 nodes including the receiver on each accepted slice with $3.89<R<5.18$. The original 39 diagnostics reproduce identically on these two full runs. Two extractions returned identical profile files. This is a consistency check of a numerical replay. The two grids also differ in integration step.

Write $t=\tau(u)$ for wall proper time carried along the outgoing null sheets, and $z=R(t)-r$ for depth. In AdS units the radial metric becomes

$$
 ds^2=-B\,dt^2+2A\,dt\,dz,\qquad
 A=a/C,\quad B=A(H/C+2Rk),\quad C=d\tau/du.
$$

The junction fixes $B(t,0)=1$. Fit tensor product splines to $B-1$ and $\log[A/A(t,0)]$ in $t$ and the inward cell index $y=N(1/r-1/R)/(1/s-1/R)$, with $N$ radial cells and emitter radius $s$. Use cubic splines for the wall factors. Include the change of $y$ at fixed $z$ when differentiating in time. The only nonzero connection with upper index $t$ is

$$
 G=\Gamma^t_{tt}=(A_t+B_z/2)/A.
$$

At the receiver $G$ equals the acceleration signed into the gap. The local normal tide is $T=G_z/A$, evaluated by a fourth order one-sided difference at depth step $10^{-4}$. Its independent Einstein prediction uses the wall stress samples. Neither value is supplied to the echoes.

## Two ray intersections

For a geodesic parameterized by proper length or proper time $l$, put $p=dt/dl$ and $\epsilon=+1$ or $-1$ respectively. Then

$$
 t'=p,\quad z'=(\epsilon+Bp^2)/(2Ap),\quad p'=-Gp^2 .
$$

Shoot the spacelike unit normal from the receiver with $p=1$. The endpoint at length $h$ gives the initial free mirror position at emission. The orthogonal future timelike velocity there has the same $p$, by normalization and orthogonality. Intersect its trajectory with the emitted null ray $dz/dt=B/(2A)$. For a held mirror adjust the base time of the normal until its endpoint at length $2h/3$ meets the ray. In both experiments the returning ray has constant $t$, so each intersection gives the receipt time directly. [primal.py](primal.py) uses DOP853 with dense output and bracketing, always checking that sampled positions remain within the extracted patch.

Let $F$ and $H_e$ be elapsed wall times for the free and held reflections respectively. The small-distance paired estimate and first-order extrapolation are

$$
 \widehat a=(2h-F)/(2h^2),\qquad
 T_h=2\widehat a^2-9(F-9H_e/2+4h)/(8h^3),\qquad
 T_*=2T_h-T_{2h}.
$$

## Local calculation in normal coordinates

Here $A$ is the normal tidal component, $t$ labels the foot of a normal and $h$ is proper launch distance. The letter $H$ below denotes the held time $H_e$.

In a round geometry choose Gaussian normal distance $x$ from the shell **into one gap**, with $t$ proper time on the shell. Take the radial sector

$$
 ds^2=-N(t,x)^2dt^2+dx^2,\qquad
 N=1+a(t)x+\tfrac12 A(t)x^2+O(x^3).
$$

Here $a$ is signed normal acceleration in the positive $x$ direction and $A=R_{0n0n}=N_{xx}/N$ at the wall, using the convention in the [trace derivation](witness.md). Exclude the delta layer from all one-sided derivatives. Assume smooth bounded derivatives through the experiment, no caustic, and no intervening interfaces. Denote $a(0),\dot a(0),A(0)$ by $a,b,A$.

Send two radial null test pulses at $t=0$ on equivalent rays in the round geometry. Use separate angular locations to avoid blocking one mirror with the other. One mirror is released freely from rest at $x=h$. The other is held at fixed $x=2h/3$ by an external force. Take test bodies, instantaneous reflections, no backreaction and ideal synchronization. The recorded quantities $F(h)$ and $H(2h/3)$ are elapsed wall times. The initial distances are proper lengths along the wall normals. They must be set independently of the return times.

For a reflection at $x=s$, integrating $dt/dx=1/N$ on the outward leg gives

$$
 u(s)=s-\tfrac12 as^2+\tfrac13(a^2-A/2-b)s^3+O(s^4).
$$

On the inward leg use $t(x)=2s-x+O(s^2)$ inside the $btx$ term of the lapse. Adding the two legs gives the held-mirror time

$$
 H(s)=2s-as^2+\big[(2a^2-A)/3-b\big]s^3+O(s^4).
$$

For the freely falling mirror the radial geodesic in wall time obeys

$$
 \ddot x=-NN_x+(N_t/N)\dot x+2(N_x/N)\dot x^2,\qquad
 x(0)=h,\quad \dot x(0)=0 .
$$

Up to reflection $t=O(h)$ this yields $x=h-[a+(a^2+A)h]t^2/2-bt^3/6+O(h^4)$. The intercept solves $s=x(u(s))$, so

$$
 s=h-ah^2/2+\big[(a^2-A)/2-b/6\big]h^3+O(h^4),
 \qquad F(h)=H(s)=2h-2ah^2+\tfrac43(2a^2-A-b)h^3+O(h^4).
$$

The choice of distances cancels the quadratic term and acceleration derivative.

$$
 C=F(h)-\tfrac92 H(2h/3)+4h=\tfrac89(2a^2-A)h^3+O(h^4).
$$

Consequently

$$
 \widehat a=\frac{2h-F(h)}{2h^2},\qquad
 \widehat A=2\widehat a^2-\frac{9C}{8h^3}=A+O(h).
$$

Each background gets its own estimate of acceleration. Matching the mass parameter per fourth power of radius, energy, radial pressure and flux leaves a scalar excess over the particle ceiling of $2L$ in this limit, with $L$ the positive scalar stress trace. This compares local geometry. No globally consistent particle trajectory or beam source is constructed. Even a measured $A$ needs separate radial data to locate that ceiling.

For the fixed-block comparison, let $M=m/R^4$ and let $E,P$ be bulk energy density and normal pressure. The angular sectional curvature is $M-1$ and the 00 Einstein equation gives $C=2E-1-M$. Substitution in the trace identity yields $A=1-3M+6(E-P)+2L$. The particle ceiling sets $L=0$ at these fixed data. Changing the bulk density can change the ceiling. The [two moving probes](witness.md) address this ambiguity.

## Reading the numbers

The [primary table](primal.csv) uses quintic interpolation. Columns below show excess over the matched particle ceiling. The first two estimates use the finer evolution. Values are rounded.

| Emission radius | Paired extrapolation at 1/128 | At 1/1024 | Metric derivative | Scalar stress |
|---:|---:|---:|---:|---:|
| 4 | 0.007919 | 0.008233 | 0.008234 | 0.008266 |
| 4.375 | 0.004618 | 0.005018 | 0.005023 | 0.005041 |
| 4.75 | 0.002395 | 0.002835 | 0.002841 | 0.002862 |

A normal crosses its first radial cell after approximately $A(t,0) R^2(1/s-1/R)/N$ in length. The three values range from 0.00119 to 0.00160 on Mesh and 0.00238 to 0.00319 on Pilot. **The smallest baseline lies inside the first cell on both grids.** At 1/1024 the extrapolated and differentiated values agree to within 0.0000052 on these tests. Both depend on the same interpolant. The maximum derivative discrepancy against the scalar stress drops from 0.0001821 or less on Pilot to 0.0000316 or less on Mesh.

Changing to [cubic interpolation](cubic.csv) changes Mesh extrapolations by less than 0.00000054 at 1/128 and by as much as 0.000210 at 1/1024. [Tripling the minimum integration subdivisions](tighter.csv) changes the smallest-baseline extrapolations by less than 0.00000007 on either grid. The coarser test reduces sensitivity to the interpolation but incurs a larger finite-distance bias. These numerical sensitivities leave the total discretization error and the behavior on other solutions open.

## Reproduction

Run **python3 -IB check_primal.py** to verify timing arithmetic and comparisons against the stored tables. To rebuild, use the SUPPLY numerical environment with the original sibling studies, and point SUPPLY at the HDBLAST_SUPPLY_20261230 directory. The first command can be omitted for a preexisting full SUPPLY cache.

~~~sh
python3 -B "$SUPPLY/collect_wave.py" "$CACHE" pilot mesh
python3 -B extract.py "$SUPPLY" "$CACHE" "$OUT"
python3 -IB primal.py "$OUT" > primal.csv
python3 -IB primal.py "$OUT" --degree 3 > cubic.csv
python3 -IB primal.py "$OUT" --steps 6 > tighter.csv
python3 -IB check_primal.py
~~~

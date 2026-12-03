# Could a passive oscillator emit the archived pulse exactly?

The earlier calculation prescribed a pulse at the outer edge of a thin region of five-dimensional space. We tested whether a single unforced oscillator at that edge could produce the same wave. For the stated initial conditions its equations rule out the exact start of the archived pulse. After that pulse ends, the simulation supplies a second test that uses the wave traveling back toward the emitter. [Prescribed launch](../../HDBLAST_AXIAL_ENERGY_ORIGIN_20261202/launch/scan.py) · [Emitter equations](../live/run.py) · [Numerical results](results.json)

## Conditions at the start and end of the pulse

Let $I$ be the wave emitted into the simulated region, $O$ the returning wave just inside the emitter, $r>0$ its radius and $\sigma$ its local proper time. The exterior has zero incoming field. For one unforced polarization oscillator with constant coupling $g>0$ and frequency $\omega>0$, primes denote $d/d\sigma$ and the equations are

$$
I=-\frac{gp}{2r},\qquad q'=rp,\qquad
p'=-\frac{\omega^2 q}{r}+gr(I+O).
$$

The older pulse rises from zero with zero slope. Its explicit smooth switch has this property exactly. The inherited field has $O(0)=0$. Matching $I(0)=I'(0^+)=0$ forces $p(0)=p'(0^+)=0$ and therefore $q(0)=0$. This excludes every initially energized oscillator in the family. With both oscillator coordinates zero, the old empty field and matter initial data give zero electromagnetic derivatives throughout the spatial grid. The wall has zero field and current, its scalar potential has zero initial slope and the neutral matter oscillator sits at its minimum. The zero field and matter solution persists under the deterministic evolution while the geometry is regular. Thus this initially empty system cannot launch the nonzero prescribed pulse either. An additional drive or different initial fields change this initial-value problem. [Pulse formula, initialization and field equations](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp) · [Finite source model](../live/emitter.hpp)

There is also an exact necessary condition on *any* open interval during which $I=0$. Then $p=p'=0$ and $q$ is constant, so

$$
r^2 O=\omega^2q/g=\text{constant}.
$$

The minimum over constants $C$ of $\max_j|r_j^2O_j-C|$ is half the sampled range. This follows by taking the midpoint of the smallest and largest values. Equivalently, if a compensating drive $f$ is added to $p'$, its normalized value $rf/g=C-r^2O$ measures the adjustment needed to keep the oscillator dark. The half-range bounds this normalized drive on the sampled history. Its magnitude in unscaled force units depends on $r$ and $g$.

We rebuilt the prescribed, unit-amplitude run on three radial meshes. The pulse cuts off at $\sigma=0.00397839041153$. The common measurement interval is $[0.004,0.012]$. The outgoing diagnostic is the characteristic at the *outer emitter* after transport across the collar. At all native probe times in this interval the incident characteristic is zero and the native cumulative emitted energy stays constant. Integrating $2r^3O^2$ over the interval agrees with the independently evolved return ledger to within $2.3\times10^{-9}$ energy units on each mesh. [Probe and tests](check.py)

| Early radial cells | Native dark samples | $r^2O$ at 0.006 | $r^2O$ at 0.010 | Half-range, 801 common times |
| ---: | ---: | ---: | ---: | ---: |
| 24 | 2,402 | −0.00425042 | 1.97809491 | 1.36373 |
| 48 | 4,805 | −0.00425048 | 1.97809492 | 1.31484 |
| 96 | 9,609 | −0.00425046 | 1.97809492 | 1.28053 |

The two listed times alone give a minimum uniform error of 0.99117 on each mesh. Each value at those two times changes by less than $4\times10^{-8}$ between the coarsest and finest runs. The 801-point result also samples the rapidly varying part of the returning wave. Its extrema are more sensitive to resolution. These are numerical checks of the exact dark-interval condition, with no certified continuum error bound.

## Energy required by the prescribed wave

On each copy of the emitter the outward net power toward the collar is $r^3(I^2-O^2)$. The power toward the exterior is $r^3(I+O)^2$. Adding the two faces and both identical copies gives the cumulative electromagnetic work

$$
L(\sigma)=4\int_0^\sigma r^3 I(I+O)\,d\sigma'.
$$

The finest run gives $\max L=1.9556012352$ at $\sigma\simeq0.00395874$ and $L=1.9556012349$ after the pulse switches off. The fixed comparison energy is $2Q_{\rm ref}=1.9560748849$ with $Q_{\rm ref}=2\int r^3I^2d\sigma$ from the inherited ledger. The difference comes from coherent interference with the returning wave. The maximum is about 0.0242% below the comparison energy. For a candidate source with cumulative geometric work $W_{\rm geom}$, its nonnegative stored energy requires initial energy across both copies of at least $\sup_\sigma[L(\sigma)-W_{\rm geom}(\sigma)]$. The waveform fixes $L$. Determining $W_{\rm geom}$ requires an actual source model. [Three-resolution load and energy checks](results.json)

## How much wave must the oscillator re-emit on the old return history?

For a second diagnostic we fed the recorded $r(\sigma),O(\sigma)$ into the emitter and allowed both oscillator coordinates at $\sigma=0.004$ to vary freely. For each of three choices of $\omega$ and $g=2\sqrt{\omega}$ we minimized $2\int r^3I^2d\sigma$ on the dark interval. This measures newly emitted energy directed into the collar across both copies. The collar returned 0.0162672 energy units over this interval on the finest mesh.

| $\omega d$ with collar depth $d=0.002$ | Least re-emitted energy on the recorded history | Fraction of returning energy |
| ---: | ---: | ---: |
| 0.5 | 0.00234864 | 14.44% |
| 1 | 0.00512018 | 31.48% |
| 2 | 0.00451283 | 27.74% |

The oscillator equation at fixed $r,O$ is linear. We integrated a driven solution and the two homogeneous solutions that span the possible initial data. The fourth-order Runge–Kutta 3/8 rule takes a step to each native forcing time and each requested measurement time, so it resolves the knots of the interpolated field. Weighted least squares gives the minimum. A second integration uses classical fourth-order Runge–Kutta on a finer uniform clock grid, the original $q,p$ variables, and direct integration of the normal equations. On the finest spatial mesh the two methods agree on all three optimal initial displacements within $1.6\times10^{-11}$, initial momenta within $6.5\times10^{-10}$ and energies within $9\times10^{-11}$. The comparison between the two finest spatial meshes changes each minimum by less than $4.1\times10^{-9}$ energy units. Changing a source in a live simulation also changes its returning wave and potentially its geometry. The numbers in this table apply only to the recorded histories and the three specified oscillator choices. [Fixed-history calculations](check.py) · [Live evolution](../live/)

From this study's directory, run

```sh
python -I -B inverse/check.py --research .. --output inverse/results.json
```

This uses the inherited launch builder, a C++17 compiler, NumPy and SciPy. Add `--traces /path/to/output` to save tube proper time, radius, characteristics and native energy ledgers for each resolution. The calculation stops before the original run's first change in mesh.

# When does the release field first cross its barrier in the live five-dimensional calculation?

Both proposed constant interactions move the extra scalar over its barrier during the **first illumination** of the contracting shell at radius about 2. This rules out a first crossing delayed to radius 120 for the two specified local continuations and initial conditions.

## Dynamical model and initial data

The starting point is the full finite-collar solver from #216. Its two-mode emitter, incoming and reflected Maxwell waves, radial gravitational constraints, shell geometry, original scalar, electromagnetic sheet and matter variables all evolve. The source is prepared at rest at the original center and positive-offset angles, with the same total energy. At shell proper time zero, the original wall fields, extra scalar $q$, and $\dot q$ vanish. The original shell starts at $a=2$, $H=0$, $\mu=4$.

The early extension uses $U_{\rm tot}(\phi,q)=U_{216}(\phi)+U(q)-V$ with $V=0.111$. Its initial stress equals the parent stress exactly. The extra potential near the barrier is specified by $x=q/F$, $A=12V/(1-2b)$, $F=\sqrt{Ab}/4$ and $q_b=Fb$,

$$
U(q)-V=A x^2\left(\frac{x^2}{4}-\frac{(1+b)x}{3}+\frac b2\right).
$$

The electric sheet field is $X=D/k$, the magnetic field is $B$, and the wall incoming and outgoing characteristics obey $O=X-I$. The gauge coefficient is $k=k_{216}(\phi)\exp[\xi\tanh(q/q_b)]$. Inherited $\phi$ derivatives of $k$ acquire this same multiplicative factor. The even interaction uses $(b,\xi,\lambda)=(0.0002,1,0)$ and the axial interaction uses $(0.0003,0,200000)$. For either mode the added scalar force, reciprocal axial contribution to the displacement equation, and radiation source are

$$
f_q=\tfrac12\partial_q k\,(X^2-B^2)+2\lambda BX, \quad
\ddot q=f_q-U'(q)-(3H+4)\dot q, \quad
\dot D\big|_{\rm axial}=-2\lambda B\dot q, \quad
\dot\rho_{\rm rad}\big|_{q}=4\dot q^2.
$$

The solver includes the scalar kinetic and potential terms in the shell stress. It tracks the opposite work on the electromagnetic sheet and credits scalar damping to radiation. An independent integral checks $\dot q^2/2+U(q)-V+\int(4+3H)\dot q^2 d\tau=\int f_q\dot q\,d\tau$. The total potential stays nonnegative on the monitored segment. The old field remains below its first potential step at $\phi=0.004$ at all first crossings.

## Times and energy at the first saddle

Times are dimensionless shell proper times. The solver stops at the first accepted state bracketing $q=q_b$ and linearly interpolates within that single step. The coarse and fine native steps are approximately $8.33\times10^{-7}$ and $4.17\times10^{-7}$. The coupled crossing times differ between meshes by at most $7.46\times10^{-10}$. The energy column divides the new scalar's kinetic plus excess potential density at crossing by the accumulated local incident fluence $\int 2I^2d\tau$. It excludes energy already deposited in radiation.

| Emitter preparation | Operator | 4× time | 8× time | 8× scalar / incident fluence |
|---|---|---:|---:|---:|
| Center | Even | 0.00218970421 | 0.00218970454 | 12.57% |
| Center | Axial | 0.00235264174 | 0.00235264213 | 7.28% |
| Positive offset | Even | 0.00216306525 | 0.00216306549 | 11.16% |
| Positive offset | Axial | 0.00231141833 | 0.00231141907 | 6.45% |

At the fine center crossings, the even and axial runs change the reflected amplitude by −21.00% and −3.82% of the unmodified incident amplitude at the same time. The corresponding changes in the incident amplitude are below two parts per million. The shell is already contracting, with $a=1.99999859$ and $1.99999729$ in the two runs. The archive includes the two accepted states' times and scalar displacements around each crossing. Across all twelve simulations the largest Friedmann residual is $2.64\times10^{-13}$, total surface-energy residual $1.05\times10^{-12}$, emitter balance residual $5.81\times10^{-11}$, and extra-scalar balance residual $7.13\times10^{-14}$.

The four runs with both new interactions disabled hold $q=\dot q=0$ through $\tau=0.0032$. At every shared accepted time before the truncated endpoint the seven stored parent columns reproduce the separately generated #216 fixture exactly on the recorded build. Independent diagnostics and angular comparisons in this archive use the same physical assumptions. The early result establishes timing under those assumptions. The simulation ends at the bracket, which leaves the eventual field trajectory, possible recapture, particle production and late universe open. Extending the additive potential down to the deep minimum while the old field is still at its own zero could give a negative total potential and would require new physical input.

## Reproduction

Run `python -I native/check.py --output /tmp/early-native.json` from the study directory. The offline study runner supplies the sibling source files registered in the study's parent-input checksums. The native run requires NumPy and a C++17 compiler (`g++` by default, selectable with `CXX`). All binary traces and compiled executables are temporary.

The gzip member contains the unmodified 62,940-byte C++ translation unit emitted by `research/HDBLAST_EMITTER_INTERFERENCE_20261203/runs/run.py` via `build(research, work)`, at `work/scan.cpp`. Its uncompressed SHA-256 is `3724b9c06ab401232b7280e8ca7a9709bd138347c010d901597480c8e68d03a3`. The byte-for-byte upstream reconstruction uses the #216 standalone archive (ZIP SHA-256 `ffa6565cb8b26134e06e810661283a255c9190c88e96c735eda516ff3a3ab293`). `prepare.py` checks the original hash and applies each readable change to a unique source location. The late scalar potential here is applied locally about the original launch solely to test its first crossing. [Original source archive](https://doi.org/10.5281/zenodo.24797763)

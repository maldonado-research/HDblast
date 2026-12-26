# Delayed directions in the gravitating annulus

[Study](README.md) · [Source law](source.md) · [Source-label code](rays.cpp) · [Second solver](grid.md) · [Raw results](results.csv)

## Geometry, powers and clocks

Use the [shared-field transport equations](../HDBLAST_THERMAL_BANDS_20261226/flow.md) and [initial slice and wall clock](../HDBLAST_THERMAL_BANDS_20261226/method.md) without changing either between cases. In units of the anti-de Sitter radius the initial mass parameter is 8 on each side of a spherical receiver at radius 2. Stationary emitters of radius 1.8 start in vacuum. The two identical annuli have four spatial dimensions. Equal and opposite normal tractions cancel in the wall force. The two absorbed powers add. Surface tension stays at $9/8$. The wall pressure of the added material is assumed to be $R/3$ with $R$ the energy per area. The constitutive law, perfect absorption and tangential isotropy are inputs.

Use the expanding branch, $z=1/r$, $F=1+z^2-\mu z^4$, $S=9/8+R$ and $H=\sqrt{S^2-F}$. Wall time $t=0$ is the event at which an ideal radial marker from launch reaches the receiver at $z_0=0.40539201703575862$. This marker can carry zero energy. The same two unit intervals on every wall clock are $[t_1-1,t_1]$ and $[t_1,t_1+1]$, where $t_1=3.671418026706$. Let $Q$ be the incoming proper power per area from both sides. Integrating $Q$ over each interval gives the corresponding mean. At closing,
$$
 E=R/z^3=\int_0^{t_1+1} Q z^{-3}dt-\int_0^{t_1+1} H R z^{-3}dt.
$$
These quantities are per unit solid angle. In the tables they are stored energy, cumulative input and expansion work respectively. The local actuator work in [actuator.md](actuator.md) has different units and takes place on the emitter.

## Causal command and tapered profile

At emitter age $s$ take the gradual turn-on and instantaneous width scale $f$ from [source.md](source.md). Define the unit control
$$
 h(s)=\begin{cases}
 \sin^4[\pi(s-0.52)/0.16]&0.52<s<0.60,\\
 1&0.60\le s\le0.635,\\
 \sin^4[\pi(0.697-s)/0.124]&0.635<s<0.697,\\
 0&\text{otherwise}.
 \end{cases}
$$
Only the control coordinate $a(s)$ is delayed. The angular map is $q=10^{-8}+[a(2-a)]^{3/2}+fG(u)$ where $q=\sin^3\theta$. The power is uniform in $u$ on the unit interval. The tilt amplitude $\delta$ sets the command peak before filtering. At each instant the stationary junction is satisfied by changing the thermal and stored parts of the source energy. An identical power history need not have identical pressure or temperature. The two controls $\delta=0$ use the same respective profiles as their trials.

The column **delay** selects a response law. All times are emitter proper times. The actuator calculation concerns exponential relaxation. Other delays can be implemented as commands in the model. A physical delay network could have additional costs.

| Code | Response coordinate $a/\delta$ | Meaning of $\tau$ |
|---:|---|---|
| 0 | $h_\tau=\int_0^\infty e^{-v}h(s-\tau v)\,dv$ | Relaxation time |
| 1 | $h(s-\tau)$ | Pure delay |
| 2, 3 | [Paired responses A, B](phase.md) with spacing 0.06 | Additional common relaxation time |
| 4, 5 | Same pair with spacing 0.0237 | Zero in the tested cases |

For $\tau=0$ use $h_0=h$. At $\tau>0$ the source-label code cuts the integral at $v=42$, bounding the omitted unit-amplitude tail by $\exp(-42)$. It splits at all joins and uses eight-point Gauss–Legendre on panels of length at most one in $v$ and 0.01 in $s$. The [retarded calculation](grid.md) integrates the harmonic segments analytically instead.

## Two transport methods

The source-label solver follows each ray stream on a grid of emission ages through 0.8. The two halves of the angular integral use $u=y^3/2$ and $u=1-y^3/2$ with weight $3y^2/2$ for $0\le y\le1$. Order the nodes by increasing angle to activate them at first arrival. Ray energies can change as streams overlap. The common metric is obtained by integrating the mass and lapse equations along the local clock and interpolating the primitives at every other stream's label. RK4 advances first in radial coordinate and then jointly with the expanding wall. The inherited [numerical scheme and output order](../HDBLAST_THERMAL_BANDS_20261226/method.md) detail the equations and the auxiliary continuation outside the wall. The [independent solver](grid.cpp) uses a fixed retarded time grid, transports the labels and logarithmic energy shift and integrates the angular distribution with a different polynomial change of variable.

A single run from this directory uses the following arguments in order. They specify labels per unit time, total angular nodes, wall resolution, amplitude, lag, taper, response code and last emission label.

    g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off rays.cpp -o rays
    ./rays 1000 16 96 .004 .005 .125 2 .8

Each output row ends at one of $0.002,t_1-1,t_1,t_1+1$. One-based columns 7 and 8 reconstruct the exposure from the wall balance and direct flux respectively. Columns 9–15 give $R,R/z^4,\mu$, cumulative work, cumulative input, stored energy and $z$. Columns 16 and 17 estimate extreme sampled labels at the receiver. The last seven columns give mass balance error, smallest sampled clock slope and incidence cosine, largest individual and integrated exchange diagnostics, direct cumulative input and initial front time.

[results.csv](results.csv) reports the final two exposure means, closing quantities and selected diagnostics. The first four fields identify a case. **beta** equals $1/8$ for tapered and zero for uniform profiles. **slow** and **fast** are minimum and maximum sampled source labels, **exchange** is the largest absolute individual fractional Kodama energy change, **residual** the largest sampled net exchange in the mass primitive. **heat** is the cumulative input under assumed perfect absorption. It provides no direct temperature inference. [Checks](checks.md) give replay options and discrepancies.

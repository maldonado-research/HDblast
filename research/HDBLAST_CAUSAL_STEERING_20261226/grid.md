# Checking the reversals on a retarded grid

[Study](README.md) · [Solver](grid.cpp) · [Checks](grid.py) · [Data](grid.csv) · [Retarded equations](../HDBLAST_THERMAL_BANDS_20261226/retarded.md)

**The response model changes even the sign of the late effect.** With command amplitude 0.004, taper $\beta=0.125$ and mean lag 0.04 in emitter time, an exponential response increases late mean flux by 0.8263%. Delaying the entire command by 0.04 decreases it by 0.3982%. Both use the same gradual launch, emitted power and receiver clock. The control has the same tapered band with zero steering.

## Separate calculation

The solver carries the label $8-s$ and the logarithmic Kodama energy shift for each stream at fixed retarded times, with $s$ the emitter age. It evolves the common mass correction and null lapse along the radial coordinate as in the [previous gradual calculation](../HDBLAST_THERMAL_BANDS_20261226/ramp_check.md). The absorbing wall samples those fields with cubic interpolation. Energy, work and mass refer to the same final wall event in each solution. The numerical representation and gate evaluation are independent of the source-label method. Both use the same physical equations.

For each ramp of length $l$ use $x=\pi t/l$ measured from its beginning. The unit command is $(3\pm4\cos x+\cos 2x)/8$, with minus on the rising ramp. Its causal first-order response with zero initial value follows by replacing a cosine of frequency $\omega$ by
$$
 \frac{\cos(\omega t)+\omega\tau\sin(\omega t)-\exp(-t/\tau)}
 {1+(\omega\tau)^2}.
$$
For the constant term use $\omega=0$. Add the previous endpoint value times $\exp(-t/\tau)$, including the homogeneous decay after the fall. At zero lag evaluate the command directly. A pure delay simply samples the original command at $s-\tau$. As a check, Simpson integration of the causal exponential kernel at 72 lag and age pairs agreed with the segment formula to within $3.5\times10^{-10}$ in unit amplitude. Truncating the integral at 38 lag units omits at most $\exp(-38)$.

Use uniform emitted energy fraction $u$ and set the angular coordinate to
$$
 q = 10^{-8}+[a(2-a)]^{3/2}
   + f\left[u+\beta\left(u^{1/3}+1-(1-u)^{1/3}\right)\right].
$$
Here $a$ is the response times the command amplitude and $f$ is the original gradual width scale. Substitute $u=y^3(10-15y+6y^2)$ before Gauss–Legendre quadrature. Its complement is the same polynomial at $1-y$. This resolves both cube roots using the weight $30y^2(1-y)^2$.

## Three sign changes

Each contrast below is trial divided by its unsteered counterpart minus one, in **parts per million**. Use $\delta=0.004$ and exponential response. The finest grid has 2700 retarded times, 16 angular nodes and radial resolution 720.

| Response time | Late mean | Closing density | Stored energy |
|---:|---:|---:|---:|
| 0.011740 | +38317.22 | +0.346 | +0.856 |
| 0.011749 | +38304.33 | −0.213 | +0.297 |
| 0.011760 | +38288.58 | −0.897 | −0.387 |
| 0.062800 | +13.945 | −1536.550 | −1536.330 |
| 0.062950 | −17.205 | −1536.489 | −1536.269 |

At 0.011749, the closing inverse radius $z$ decreases by about 0.170 parts per million. The larger surface volume compensates for the density drop, since stored energy per unit solid angle is $R/z^3$. The first two crossings are extremely close. The samples give numerical sign brackets, with no proof of uniqueness or of the precise crossing times.

For comparison, increasing the amplitude to 0.005 gives a 5.7096% late gain at lag 0.007 and 5.5313% at 0.008 on the middle grid. These values straddle the previously chosen benchmark of 5.6824%. The benchmark is a model comparison.

## A pair with matching Fourier magnitudes

Let $h_\tau$ denote the causal exponential response of the unit command, with $h_0$ the command itself. All values before emitter time 0.52 are zero. The two extra histories use
$$
 a_2(s)=\delta[h_\tau(s)+3h_\tau(s-0.12)]/4,\qquad
 a_3(s)=\delta[3h_\tau(s-0.06)+h_\tau(s-0.18)]/4 .
$$
Each delay law is the reflection of the other about 0.09. In Fourier space, putting $v=\exp(-0.06 i\omega)$, their multipliers satisfy $3v+v^3=v^3\overline{(1+3v^2)}$. The steering coordinates have equal Fourier magnitude over the full time axis. The equality need not persist in a finite window or for nonlinear functions of steering such as the band edge or source pressure.

With $\delta=0.004$ on the middle grid, the late changes are +0.54533% and −3.11595% at $\tau=0$. They are +0.55657% and −3.47450% at $\tau=0.005$. These opposite signs survive both numerical resolutions. The last term of $a_3$ first turns on at emitter time 0.70, beyond the sampled source labels at closing in the [source-label calculation](results.csv).

For a shorter pair, change the spacing from 0.06 to 0.0237 in both laws. Modes 4 and 5 use the same weights as modes 2 and 3 at delays $(0,0.0474)$ and $(0.0237,0.0711)$ respectively. At $\tau=0$ the last term ends at $s=0.7681$. This places the entire support of both steering coordinates inside the interval tested for the source. The middle grid gives −0.06096% and +0.04466% for the two late contrasts. The wall still measures a finite window and need not have received every part of either history by closing.

## Reproduction

With Python 3.12 and g++, run the following from the study directory. The first command checks all 64 stored rows and replays the 29 coarse cases. The second replays all three grids.

    python3 -IB grid.py
    python3 -IB grid.py --refine

To run a single comparison, pass the retarded grid count, angular order, radial resolution, command amplitude, response time and taper. The optional seventh argument selects exponential response (0, default), pure translation (1 or **delay**) or a paired history (2 or 3 for the wider spacing, 4 or 5 for the shorter spacing).

    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math grid.cpp -o grid
    ./grid 1800 12 480 0 0 .125
    ./grid 1800 12 480 .004 .04 .125
    ./grid 1800 12 480 .004 .04 .125 delay
    ./grid 1800 12 480 .004 .005 .125 2
    ./grid 1800 12 480 .004 .005 .125 3
    ./grid 1800 12 480 .004 0 .125 4
    ./grid 1800 12 480 .004 0 .125 5

The solver echoes the six numerical arguments, followed by one group for each of the three exposure edges. Each group reports the incident flux integral since the previous edge, radiation density, cumulative input, cumulative work and inverse radius. The final four values are maximum sampled absolute residuals for mass, wall speed variable $S+H$ and input energy, then the maximum sampled absolute logarithmic energy shift. The CSV records the mode code in the delay column separately.

Between meshes (900, 8, 240) and (1800, 12, 480), the largest change in normalized contrast over 29 shared cases was $3.96\times10^{-6}$ or less. The six cases shared by the last two meshes changed by less than $8.5\times10^{-10}$. These comparisons cover earlier and late means, closing density, cumulative energy and work, inverse radius and stored energy. The finest mesh had maximum sampled mass, speed variable and energy residuals below $3.1\times10^{-8}$, $5.7\times10^{-11}$ and $1.74\times10^{-9}$ respectively. These are empirical checks. The underlying ray approximation, actuator model and boundary conditions still need physical justification.

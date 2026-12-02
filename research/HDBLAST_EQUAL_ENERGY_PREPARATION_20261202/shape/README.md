# Does reversing the pulse in time change charged-particle production?

This test uses the same coupled wall, finite bulk annulus, outer source, microscopic parameters and initial conditions as the unit-amplitude run in the [axial energy study](../../HDBLAST_AXIAL_ENERGY_ORIGIN_20261202/launch/scan.py). The input is the incoming field characteristic at the source. The measured outcome is the first accepted time step in which the wall's charged daughter rest-energy variable becomes positive.

## What happens at the wall

On the native mesh the original pulse and its negative both first produce positive charged rest energy inside the wall-time interval $[6.25162505,6.25163839]$. The exact reversal and both matched reversals allow the wall to expand past radius 120 with zero charged rest energy. The original and its negative give the same formation interval on the doubled mesh, $[6.25005820,6.25006487]$, and all three reversal tests again give zero through the registered radius limit. The finest mesh gives $[6.24988148,6.24988481]$ for the original and sign-flipped pair. Each positive reversed waveform again reaches the radius cutoff with zero charged rest energy. With the energy and its time centroid matched, the radius stop occurs at 11.12065674, 11.12068878 and 11.12068865 on the three successive meshes.

The moving wall already distinguishes the two waveforms during their passage. These cumulative energies and wall variables are evaluated at the same early wall time, 0.009, on the native mesh. All three listed launches emit 0.97803744 in proper energy. The outgoing energy counts only what has left the wall by that time.

| Source | Incident energy at wall | Outgoing energy at wall | Wall scalar | Scalar velocity |
| --- | ---: | ---: | ---: | ---: |
| Original | 0.976150 | 0.012818 | 0.001941 | 0.482339 |
| Reversed, energy matched | 0.976103 | 0.042868 | 0.002622 | 0.474635 |
| Reversed, energy and mean emission time matched | 0.976103 | 0.036959 | 0.001900 | 0.474356 |

Moving the reversed pulse later restores the source-energy centroid of 0.00274917. At this matching point the native run shifts the onset by 0.00152000872 and uses $\lambda=-1.1443\times10^{-8}$. Over all three mesh calibrations, the Fourier-magnitude discrepancy for this case is bounded by $2.94\times10^{-8}$ times the zero-frequency magnitude. Even then, the wall sends back roughly 2.88 times as much energy by the early checkpoint as in the original run. At the radius cutoff the fixed-onset and delayed matched reversals reach peak scalar values of 0.22736 and 0.22817 respectively, below the model's first preparation step at 0.36 and its decay midpoint at 0.53. Thus source energy, signed field area, duration and mean emission time together permit different first-formation outcomes within this benchmark. The delayed case changes the onset. Each case measures the response of one specified shell to the full history of the arriving wave. Assigning the difference to a particular Fourier phase or nonlinear term would require a further intervention. Application to the early universe would require a physical source for the pulse and an observational test.

## Five launches

Let $I(u)$ denote the original positive pulse on the emitter's proper clock, $0\leq u\leq T$, with $T=0.001[3+\ln(39)/4+0.0625]$. Four cases begin and end on the same source-clock readings. They are the original $I(u)$, the sign control $-I(u)$, the reflected pulse $g(u)=I(T-u)$, and an energy-matched version of $g$. A fifth case delays the reflected pulse while matching both its energy and its energy-weighted time of emission to the original. All five have duration $T$. All times and energies here use the parent solver's units.

A pure time reversal preserves the area $A=\int I\,du$ and the entire source Fourier magnitude spectrum. Indeed $\widehat g(\omega)=e^{-i\omega T}\overline{\widehat I(\omega)}$ for real $I$ with the $e^{-i\omega u}$ convention. The actual incoming proper energy per unit three-sphere solid angle is $E=2\int r(u)^3 I(u)^2\,du$. Since the emitter radius $r(u)$ evolves, equality of the field spectra permits a small difference in measured $E$. The spectral identity holds for $I$ in the source clock. Propagation through the evolving geometry can change the waveform that reaches the wall.

To also match $E$, set $h(u)=u+\lambda u(1-u/T)$ and launch $g(h(u))h'(u)$. This map fixes the endpoints, preserves $A$ by substitution, and stays positive inside the support for $|\lambda|<1$. We fit one scalar $\lambda$ to the actual forward $E$ on each mesh using independent short integrations through wall proper time 0.009. Each resulting launch then runs through the original wall-formation diagnostic and stopping rules. Forward, pure-reversal and sign-control histories use no fitted parameter. Source telemetry at each accepted step supplies a separate quadrature of $E$, $A$, and the energy-weighted time of emission.

For the fifth case, we translate the warped pulse by $d$ on the moving emitter's clock, so its support becomes $[d,d+T]$. We solve two equations for $\lambda$ and $d$ using finite-difference Newton steps and fresh short simulations. The targets are $E$ and $\bar u=2\int u r(u)^3 I(u)^2\,du/E$, evaluated on each launch's own live geometry. A translation preserves signed area and Fourier magnitudes. Matching $\bar u$ controls the first moment of emitted energy while allowing higher time moments and the absolute onset to differ.

## How much does energy matching disturb the spectrum?

The matched waveform $G=g(h)h'$ obeys

$$
\sup_\omega \frac{\bigl||\widehat G(\omega)|-|\widehat I(\omega)|\bigr|}{A}
\leq \frac{|\lambda|}{1-|\lambda|}+\frac{|\lambda|T\max I}{2A}.
$$

The triangle inequality bounds the numerator by $\|G-g\|_1$. The Jacobian term contributes at most $|\lambda|A/(1-|\lambda|)$. For the other term, $h(u)-u$ has one sign and absolute value at most $|\lambda|T/4$. Integrating $|g'|$ over each shifted interval and reversing the order of integration bounds its contribution by $(|\lambda|T/4)\int |g'|$. The positive pulse has one maximum and vanishes at both ends, so $\int|g'|=2\max I$. The executable evaluates a conservative bound using the analytic peak and a lower bound for $A$ obtained by integrating the untapered interior exactly. The implementation also checks the full complex identity against accepted source samples at 121 frequencies from zero through 30 cycles per pulse. The normalization is the zero-frequency magnitude $A$. At frequencies where the reference spectrum is tiny, the fractional change relative to that individual frequency may be large.

## Reproduce

From the repository root, with Python, NumPy, SciPy and a C++17 compiler installed, run

```sh
python research/HDBLAST_EQUAL_ENERGY_PREPARATION_20261202/shape/run.py \
  --research research --output /tmp/hdblast-shape.json --jobs 3 \
  --traces /tmp/hdblast-shape-traces
```

The optional trace files are NumPy archives containing wall time `t`, emitter proper time `sigma`, emitter radius `r`, incoming characteristic `I`, and the solver's running `emitted` energy. The three meshes use 24, 48 and 96 early radial elements and 6, 12 and 24 late elements respectively. The solver adjusts its time step with the mesh. Each launch uses the parent's positive-rest diagnostic and finite stopping rules. The calculations share the same equations and implementation.

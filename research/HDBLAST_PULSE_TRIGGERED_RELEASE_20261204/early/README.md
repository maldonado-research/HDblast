# Would the first illumination have triggered the new scalar much earlier?

Both late release operators also cross their classical barriers near **radius 2** in a replay of the original launch fields. This supplies a timing constraint. A model placing the new scalar in the false minimum at radius 120 has to explain its earlier history. The initial condition in the late calculation alone cannot establish that it stayed there.

## Data and receiver assumptions

We rebuilt the two expanding emitter preparations from the start of the parent calculation on both the fourfold and eightfold radial grids. We recorded the original shell proper time $t$, radius $a$, expansion rate $H$, incoming characteristic $I$, wall electric and magnetic fields $X,B$, and the parent gauge coefficient $k_{\rm bg}(t)$. The stored interval runs from emission at $t=0$ through $t=0.0032$. The parent solver writes every time step in this interval. The largest step was $8.334\times10^{-7}$ on the fourfold mesh and $4.167\times10^{-7}$ on the eightfold mesh. The emitter's faster oscillator frequency was about 6047 in the parent proper-time units. The replay also checks the much faster field changes when the pulse first reaches the wall. [Parent source definitions](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/run.py) · [Registered launches](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json)

Start the added field at $q=\dot q=0$ at $t=0$, with $a=2$ and $X=B=0$. Use the late model's $V=0.111$, small-oscillation frequency 4, scalar damping 4, and $F=\sqrt{12Vb/(1-2b)}/4$. For the gauge-kinetic example $b=0.0002$, the axial coupling vanishes and the relative gauge coefficient is $k/k_{\rm bg}=\exp[\tanh(q/(Fb))]$. For the axial example $b=0.0003$, $k=k_{\rm bg}$ and $\lambda=2\times10^5$. Extending either operator to the beginning of the launch is an explicit model choice. The pulse, geometry and parent coefficient come from the earlier calculation without this new degree of freedom. [Late model](../transition/model.py)

The primary local-sheet replay uses the prescribed $a,H,I,k_{\rm bg}$ and evolves the scalar, magnetic field and electric displacement $D=kX$ together,

$$
\ddot q+(3H+4)\dot q+U_q=\tfrac12 k_q(X^2-B^2)+2\lambda BX,\qquad
\dot B=2X/a-2HB,\qquad
\dot D=-2HD-2kB/a-2(X-2I)-2\lambda B\dot q .
$$

The outgoing wave is $O=X-I$. The recorded $k_{\rm bg}$ is the gauge coefficient of the original scalar, which is itself evolving during the old launch. Using electric displacement automatically includes this variation. The energy ledger includes the resulting background work $\dot k_{\rm bg}(k/k_{\rm bg})(B^2-X^2)/2$. We also ran (i) a probe scalar on fully prescribed parent $X,B$ and (ii) a responding sheet whose baseline coefficient is held at the later endpoint value of approximately 0.04 throughout. The latter differs from the early parent value of 0.001.

## First barrier crossings

| Preparation and resolution | Gauge-kinetic coupling, local-sheet crossing time | Axial coupling, local-sheet crossing time |
|---|---:|---:|
| Fourfold center | 0.00218970461 | 0.00235264225 |
| Eightfold center | 0.00218970464 | 0.00235264246 |
| Fourfold positive half-angle | 0.00216306567 | 0.00231141921 |
| Eightfold positive half-angle | 0.00216306562 | 0.00231141943 |

All crossings here occur during the original slight contraction. In the eightfold center calculation the scalar's energy gain above the false minimum at its first crossing is **12.57%** of the gross incoming fluence for the gauge-kinetic example and **7.28%** for the axial example. Most of that gain is kinetic at this early crossing. The gross incident fluence is $2\int I^2dt$; outgoing radiation and the wall sheet have their own energy accounts. At crossing, the local response changes the outgoing characteristic relative to its original value by −21.0% and −3.82% of the instantaneous incoming characteristic, respectively. For every coupled crossing the combined scalar and sheet energy ledger closes to within $2\times10^{-6}$ of the gross incident fluence, allowing for expansion, scalar damping and the prescribed coefficient work.

Prescribing both parent fields gives eightfold center crossing times of 0.00217578 and 0.00235183 for the gauge-kinetic and axial examples. Holding the local sheet's baseline coefficient at its *late* value gives 0.00236863 and 0.00306855. The existence of an early crossing survives all three receiver choices. [Machine-readable results](results.json)

Turning both operators off leaves the new scalar exactly at rest and recovers the parent's measured $X(t)$ with peak absolute error below $8.5\times10^{-6}$ on fields that reach amplitudes above 8. Removing the incident characteristic in the coupled replay leaves the initially empty electromagnetic sheet and new scalar unexcited. We interpolated the input linearly and advanced the receiver using fourth-order Runge–Kutta, checking two substeps per original step and retention of only every fourth sample on the finest center run. The coupled crossing time changed by less than $2\times10^{-8}$ and crossing velocity by less than $3\times10^{-4}$ relative. The change between the two parent radial grids is below $4\times10^{-9}$ in crossing time for the primary local-sheet replay.

This calculation ends at the first crossing; a field can cross and later return. The original bulk incident field, geometry and parent scalar trajectory are held fixed while the local receiver responds. Radiation coming back from a changed outgoing wave and the stress of a globally enabled field require evolving the original bulk, parent scalar, source and wall together from consistent initial conditions. A screening interaction that turns the new operators off during early illumination would also need explicit dynamics. The replay establishes an early-trigger problem for the assumed continuing operators; it does not determine the new field's actual state at radius 120.

## Reproduce the original incoming fields

The main study runner authenticates the two saved matter files and uses the compact early-time fixture. To regenerate the fixture from the C++ source, extract the #216 standalone package or use its complete repository checkout. With a C++17 compiler and the parent Python dependencies installed, run

```sh
python -I -B export.py --research /path/to/extracted/research --output /tmp/hdblast-early-history.npz
```

The exporter uses the original preparation angles, source energy, grid and step settings. It shortens the run's endpoint to $t=0.007$ and retains the first native sample at or beyond $0.0032$ in the exported prefix. The four arrays each have seven columns in the order $t,a,H,I,X,B,k_{\rm bg}$. The original standalone ZIP used for this regeneration had SHA-256 `ffa6565cb8b26134e06e810661283a255c9190c88e96c735eda516ff3a3ab293`. Re-exporting independently produced `428a43efbbe6530c2af0a54c2842376fb66ae9255d63812d8bd66cabb9e1587b` for the committed fixture on the primary stack. Different compilers can change the low bits of an independently rebuilt C++ trajectory. [Previous standalone release](https://doi.org/10.5281/zenodo.24797763) · [Export](export.py) · [Receiver replay](check.py)

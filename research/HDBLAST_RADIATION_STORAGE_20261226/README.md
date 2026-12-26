# How long can the emitter hold light?

**Ricardo Maldonado · HDblast · 26 December 2026**

[Illustrated report](storage.pdf) · [Interactive timing test](https://maldonado-research.github.io/HDblast/arrival/#storage) · [Reproduce the study](checks.md) · [Previous edition](https://doi.org/10.5281/zenodo.25665583)

A beam cannot stop radiating in its old direction immediately if the emitter contains an exponentially leaking population of those rays. Here we put that radiation into the source's gravitational pressure and energy balance. **The model can still brighten a late exposure at fixed emitted power.** It has much less freedom to hold the radiation than a propagation calculation alone suggests.

## What has to change

The [previous study](../HDBLAST_CAUSAL_STEERING_20261226/README.md) delayed the steering mechanism and assigned the beam angle at emission. We now assign the direction at entry into a passive store. Earlier directions continue to contribute as the store empties. Two disjoint groups of frequencies have exponential residence times $\tau$ and $2\tau$. The shorter time $\tau$ is the parameter in every table. It differs from the response time of the steering mechanism. Times are in anti-de Sitter units with light speed one.

1. **Exact tracking fails.** In any fixed direction where radiation was present, positive exponential survival precludes an abrupt return to zero. The [tracking bound](obstruction/obstruction.md) works for arbitrary nonnegative feeds and mixtures with a positive minimum lifetime. At $\tau=0.00016$, matching the old wider B profile would require removing over 431 parts per million of total outgoing power at emitter age 0.6425. Without removal and with matched total power, the angular distribution must differ from that target by more than 144 parts per million in total variation at one of two specified ages. These are source bounds.
2. **The source sets a time limit.** Give stored radiation the pressure of an isotropic gas along three surface dimensions. With the stated steering reserve, the [local constraints](budget/budget.md) admit $\tau\le0.000162$ and exclude $\tau\ge0.0001624$. The exclusion already applies at age 0.10, before steering begins at 0.52. A [local numerical search](budget/near.py) puts the boundary near 0.000162208. The small gap between the rigorous bounds remains open.
3. **A passive release law can meet the power demand.** Feed the two branches at $(J+\tau_i J')/2$, where $J$ is the required total outgoing power per area. Starting empty, each branch emits exactly $J/2$, with a different mixture of past directions. The [frequency calculation](spectral.md) assigns alternating bands of fixed physical frequency to the branches. Each can supply more than 47.4% of full continuum power per angle, above the required 44.01% ceiling. The proof includes a finite count of angular harmonics with continuous normal frequencies and an upstream entropy test.

## What reaches the wall

The [shared gravitational evolution](sim/README.md) tracks overlap, redshift, expansion work and absorption. Compare against an unsteered band with the **same** residence times and power history. A and B within a pair have equal full-time steering Fourier magnitudes and different phases. Radiation pressure and the spectrum of the emitted particles can differ. A positive number below means that steering increases the mean received power per area during the fixed late exposure.

| Shorter residence time | Wider A | Wider B | Short A | Short B |
|---:|---:|---:|---:|---:|
| 0 | +0.5566% | −3.4745% | −0.0610% | +0.0447% |
| 0.00010 | +0.5567% | −3.4848% | −0.0937% | +0.0291% |
| 0.00016 | +0.5568% | −3.4909% | −0.1132% | +0.0199% |

These are [source-label results](sim/observations.csv). At 0.00016, wider A delivers **0.0242% less** cumulative energy through closing even while its late mean rises. Its predecessor exposure is dimmer. Each of the other three controls also delivers less cumulative energy than the corresponding unsteered case. No extra supply of power is inferred from a brighter interval.

**Timing sensitivity.** Of 126 sampled starts of a unit exposure, the wider pair has opposite signs at 76 with either nonzero residence time, compared with 77 at zero. The shorter pair has opposite signs only at the original late start in all three cases. Both numerical implementations agree on the signs of all 1,008 shifted contrasts at the two admitted positive residence settings. The overlapping intervals are correlated. The pairs were selected in the earlier study for their sign changes. These are sensitivity checks, with no probability or observational significance attached.

**Failed cases.** Ignoring the source budget, short B changes from +0.0018% at 0.00028 to −0.0042% at 0.00032. Both settings violate the pressure bound for this model. A calculation that evolves only the exterior radiation would miss that failure.

## What this establishes

The inequalities constrain a specified source and store. The two transport implementations give [numerical evidence](retarded/README.md) for that model. The calculation assumes geometrical optics, an initially empty store, no angular scattering during storage, a stationary source with a controllable work store, a prescribed pressure law and a perfectly absorbing receiver. A beam that changes direction inside the store, a direct transmission path or coherent interference can evade the tracking argument.

The remaining issue is whether a physical wave scatterer can approximate these currents. It must supply the switching work, maintain the assumed stored stress, and account for newly generated frequencies, angular redistribution, noise and returning flux. A decisive next calculation would derive those quantities from one scattering model and recheck the reserve before evolving the shell. Microscopic production and thermalization of visible particles are separate tests. No observation of a higher-dimensional origin of the Big Bang is claimed.

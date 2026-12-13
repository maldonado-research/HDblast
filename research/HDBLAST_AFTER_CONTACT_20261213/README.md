# How stable is the electric field after first contact?

[Illustrated summary](brief.pdf) · [Zenodo edition](https://doi.org/10.5281/zenodo.25144818) · [Previous initial state](../HDBLAST_INITIAL_STATE_20261213/README.md) · [Incident signals and pair energy](../HDBLAST_PAIR_SOURCE_20261213/README.md)

The HDblast hypothesis asks whether an event in a higher-dimensional space could have supplied the energy of a hot Big Bang. Before interpreting an early current as heating, we need to know how much of the signal comes from the way we define the current. Here the electric field is remarkably insensitive to adding high momenta over a finite range. A choice of how to subtract the local vacuum response has a much larger effect. Fixing two low-frequency responses removes this arbitrary reference dependence.

## What changes the field?

We start two waves on a contracting shell with magnetic amplitudes $x_0$ satisfying $|x_0|^2=10^{-35}$ and zero electric amplitudes $y_0$. At each spatial site charged quantum states evolve with the local electric field and the changing mass. Their current affects the waves and their energy and stress affect the motion of the shell. The scalar, shell, waves and quantum states evolve together.

Let $T=20000$ in **conformal time** $\eta$. Compare runs at the same $\eta$ with the same magnetic vector, incident signal and resolution. The following bounds apply to either incident signal at either archived resolution. The fixed momentum radius $K$ runs from $10^8$ to $2.5\times10^{10}$ in model units for either arrangement of the two wave maxima. For separated maxima the range extends down to $4\times10^6$.

| Change in the equations or initial data | Bound on the result |
|---|---|
| Vary the cutoff, placement of the maxima, either of two initial spinor preparations and the initial gap convention, even together. Keep the reference momentum at one. | The electric coefficient vectors stay within $6.7\times10^{-21}$ throughout. This is **less than 0.00056%** of either terminal norm. |
| At the same cutoff with the original preparation rule, lower the reference momentum from one to the contact mass $\mu\simeq0.28612$. Keep the trial charge $q=0.303$ fixed and recompute the initial state and history without compensation. | The terminal norm **increases by 0.192% to 0.217%**. The lower limit exceeds 340 times the preceding upper limit. |
| Fix the two static responses as specified below, with the original preparation rule and all other inputs fixed. | The reference momentum cancels exactly from the initial equations and the evolution. |

These are analytical bounds. The [trajectory comparison](compare.md) uses the terminal electric norm for normalization because the field starts at zero. Changing a wave profile changes the field at a point even if the two wave coefficients agree. The second comparison changes finite model coefficients and need not describe a change in a physical coupling.

## How much work could be reversible?

Write $\widetilde{\mathcal J}$ for the current after subtraction. We compare signed electric work with **terminal electric energy**, using the original preparation rule,

$$
 \mathscr R=\frac{\int_0^T y\cdot\widetilde{\mathcal J}\,d\eta}{|y(T)|^2/2}.
$$

| Convention | Lower bound on the ratio, in percent | Upper bound, in percent |
|---|---:|---:|
| Reference one, no compensation | +0.1698% | +0.1748% |
| Reference $\mu$, no compensation | −0.0244% | −0.0191% |
| Match both static responses to zero | −0.0024% | +0.0024% |

In the original convention a term proportional to $y'$ integrates to a constant times the terminal electric energy. It can be assigned to the wave energy without changing the trajectory. The [refined bound](refine.md) isolates this term and sharpens the wider bounds in the [first proof](history.md) and [change of scale](sensitivity.md). In dimensionless units $|\mathscr R-\chi|<0.000024$. Start with $0.001722<\chi<0.001724$ for the first row. Subtract between 0.001939 and 0.001942 for the second. Set $\chi=0$ for the third. [Arithmetic checks](calibration.py) include the conversion to percent.

A single reference scale cannot zero both the electric and mass responses. We [fix two constant coefficients](calibration.md) at the contact mass and propagate the resulting energy and trace consistently. This is a choice of normalization. Within the uncompensated family at least one zero of the work exists, and every such zero between $\mu$ and one lies between 0.323 and 0.335. The signed work includes reversible polarization. It omits the separate mass work and gives no lower bound on heat or late particle yield.

## Can a pulse undo every excitation?

Download the [offline explorer](explorer.html) and open the saved HTML in a browser to compare the calibration bounds, short pulse and stored linear results.

In a separate test the electric field returns to zero and its time integral is also zero. That removes the boundary contribution to the work for any constant subtraction on a fixed history.

* [Finite pulse proof](return.md) shows that a nonzero pulse cannot return every occupied mode to vacuum across a continuous momentum ball at constant positive mass, even when the field rotates. Cancellation at selected momenta is possible. A separate endpoint argument applies to the contracting shell, where the initial state can already carry energy.
* [Quantitative example](short.md) gives a prescribed short pulse. Its final particle count exceeds the specified local constant-field estimate by a factor of 90 at the reference strength and 48,000 at half strength. The numerical counts at cutoff 4 fall from about $1.74\times10^{-5}$ to $4.38\times10^{-6}$ in model units. The ratio grows because the local prediction drops even faster.

The pulse examples use an imposed field. Neither the waveform nor the large ratios have been inferred for the evolving shell.

## What changes if we extend the calculation?

A separate **linear** test freezes the mass, starts with the magnetic seed and applies no further force. Between $K=10^8$ and $2.5\times10^{10}$ the normalized acceleration $y'(\eta)/y'(0)$ of either harmonic changes by less than $1.8\times10^{-10}$ through $\eta=906000$ with the original preparation. This longer interval applies only to that linear problem.

* [Electric response](electric.md), [spectral bound](spectral.md) and [numerical comparisons](numeric.md) give the kernel, the uniform bound and independent time and frequency checks. [Stored values](numeric.json) include 14 sample times at four radii.
* [Time inversion](continuum.md), [critical behavior](critical.md) and [prescribed forcing](weighted.md) explain how a formal extrapolation past a singular radius near $1.33\times10^{280}$ can produce a growing term even though a limit exists on compact time intervals. This extrapolation lies far outside the shell calculation.
* [Single oscillation](modes.md) removes that term for a free seed by changing the prepared state. Subsequent forcing can excite it again. [Contact construction](match.md) checks that both waves can start this way with gravity and changing mass. The exact cosine applies only to the free linear test.
* [Mass response](trace.md) treats a distinct linear feedback problem. [Comparison with earlier work](related.md) checks the spinor vacuum polarization, records precedents for the growing response and describes the literature and repository review.

## Reproduce the checks

Keep all three research directories side by side as in the ZIP or repository. From this directory, with Python 3.12 and the versions below, run

~~~sh
python -m pip install numpy==2.3.5 scipy==1.17.0 mpmath==1.3.0
python -I -B verify.py
~~~

[The driver](verify.py) verifies the [file hashes](SHA256SUMS), runs both earlier studies and executes the new calculations. The [workflow](../../.github/workflows/after-contact.yml) includes the exact wheel hashes for its Linux container. [The PDF source](brief.py) additionally uses Matplotlib. The programs check inequalities and numerical reconstructions. The analytical arguments in the notes require human review.

## Where the conclusion stops

This is a two-wave local approximation. Fermions do not travel between sites, feel magnetic deflection or collide. A finite range of cutoffs cannot establish a nonlinear continuum limit. The conformal clock differs from shell proper time and from the earlier rescaled time. The coupled estimate stops before the large pulses. A useful next test would hold the response coefficients fixed, evolve through a complete pulse and field decay, and independently measure residual excitation energy, mass work and energy returned to the wave. Even residual excitation would require a separate test of thermalization. Nothing here establishes an extra dimension or a cause of the Big Bang.

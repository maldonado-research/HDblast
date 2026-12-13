# Can interference erase the energy cost of an electric impulse?

Ricardo Maldonado · HDblast · 13 December 2026 · [Illustrated summary](brief.pdf) · [Zenodo edition](https://doi.org/10.5281/zenodo.25142899) · [Previous study](https://doi.org/10.5281/zenodo.25141685)

**A charged quantum field can give energy back. Even so, in a specified two-wave shell model, interference cannot make a large electric impulse cheap enough to stop the scalar field during the interval tested.** This conclusion no longer needs a rule that counts every crossing of a momentum as a fresh pair.

The physical question is whether the energy of a higher-dimensional disturbance could pass through a scalar field to ordinary matter. [An earlier calculation](https://doi.org/10.5281/zenodo.25140746) found a reversal of the scalar when only one of two waves could make charges. The next study excluded that reversal under a prescribed production law. Here we retain the complex amplitudes of the Dirac field, including the phases that permit destructive interference. Separately, we let particles travel in magnetic fields using a specified rate.

## What would it take to stop the scalar?

Electric impulse is the time integral of the electric field. A large change sweeps across a band of momenta. A logarithmic scattering inequality from magnetic resonance limits how thoroughly quantum transitions can cancel across that band. In the shell equations a limit on impulse also limits the work extracted from the scalar. These two facts give a test.

1. Imagine either of the two waves reaching its trial impulse first. Bound the **total** energy available to both waves and the charged field up to that instant.
2. Count the minimum excitation energy in selected regions of the sphere. Near one pole the short wave is weak. Elsewhere two nearly parallel or antiparallel waves behave almost like one direction. Each region tests a different possible first crossing.
3. At momentum cutoff $K=10^8$, either crossing alone would require more than **4.53 million** comoving energy units. The whole budget is below **4.13 million**. Thus neither crossing can occur. These are bounds at hypothetical events, not measured energies.

For the two specified spatial profiles with maxima together or apart, positive curl harmonics 3 and 12, both incident signals and both input resolutions, this gives

$$
 r_{\rm waves+charges}<8.3\times10^{-19}\quad(0\le t\le.002),\qquad
 u_{\rm scalar}>.118\quad(300000\le s\le.002\lambda).
$$

The first quantity is a density in shell units, the second a velocity. The rescaled time is $s=\lambda t$ with $.002\lambda\simeq905082$. The shell is contracting. The retained momentum space is a continuous ball of finite radius in fixed canonical coordinates. The radius is a regulator in model units. It has no inferred physical value. The bound varies with it.

## Which assumptions matter?

| Question | Calculation | Result and scope |
|---|---|---|
| Can phases be retained throughout? | [Scattering estimate and shell work](scattering.md), [rotating fields](cone.md), [separate limits](rectangular.md) | Yes for independent homogeneous Dirac fields at each site, with an instantaneous vacuum at contact. The two-wave proof covers $10^8\le K\le2.5\times10^{10}$ for both geometries, starting at $4\times10^6$ for separated maxima. |
| What if the field begins an interval already excited? | [Unknown incoming state](windows.md) | On 12 selected windows of archived fields the sum of the two endpoint energies exceeds $1.25\times10^{-5}$ in every case. The net gain may be negative. |
| Can a constant parallel magnetic field erase the signal? | [Landau levels](levels.md) | For a homogeneous patch at a specified impulse the count exceeds 93% of a constant-field reference, for every constant parallel strength. |
| Can particles move through a magnetic field? | [Invariant local rate and transport](proper.md) | Under the stated rate, retention, birth momentum and work assumptions, both signs of curl and gradients through 4096 give $r<9.1\times10^{-14}$ with the same late velocity conclusion. This is an analytical bound on a finite band. |
| Does the local rule work for opposite pulses? | [Smooth Sauter pulses](opposite.md) | For the specified strengths .02 to .046, widths 1000 to 10000 and delays at least 80 widths, the final number and energy agree with two fresh local estimates within 0.19%. At fixed strength in .031 to .032 and fixed delay in widths, each error changes sign as the width increases. |
| Is there a universal correction factor? | [Matched peaks and a counterexample](counterpulse.md) | No positive lower factor holds for arbitrary repeated histories. The final count relative to the local prediction can exceed 6.53 for a short pulse and fall below 0.0000349 for an extreme train of a trillion periods at exactly the same peak. |

Only the first and fourth rows constrain the dynamical shell in their respective models. The window test uses recorded histories as external fields. The other pulse comparisons use prescribed backgrounds. None of the examples fixes the particle yield of the actual shell.

## Reproduce the calculations

Use Python 3.12 with NumPy 2.3.5 and SciPy 1.17.0. The single command below checks the study manifest, unpacks four hash-verified parent files into an ignored directory, reruns the archived shell checker and executes every new comparison. Run in a fresh copy with assertions enabled.

~~~sh
python -I -B verify.py
~~~

Optionally append the path to `HDBLAST_SPHERICAL_CURRENTS_20261213.zip` from the [parent edition](https://doi.org/10.5281/zenodo.25141685). This checks its full digest and compares the inherited launch inputs, their manifest, the previous knot checker and the four stored field histories byte for byte. To redraw the PDF, run `python brief.py` with Matplotlib installed in a separate copy.

The inequalities use integer and rational arithmetic, including outward enclosures of transcendental factors. [Numerical quadrature and coherent spinor integrations](opposite_check.py) separately compare with [stored values](opposite.json). The archived shell checker prints earlier rate-based results as well. Only its incident and scalar enclosures are inputs to the coherent proof. The checkers test arithmetic and reproducibility. The written arguments require mathematical review.

## Limits and next physical test

A finite instantaneous subtraction makes the excitation energy positive and gives a matching work identity. A renormalized current and stress can contain additional terms. The local spinors do not move between sites or respond to magnetic forces. Higher waves and the longitudinal electric fields required by a spatial charge distribution can alter the argument. The [previous charge test](https://github.com/maldonado-research/HDblast/tree/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_CHARGE_BALANCE_20261213) illustrates why energy alone cannot establish Gauss's law.

A useful next calculation is to evaluate the renormalized current and stress together on the same archived fields, with a common initial state, and check their work identity as the momentum cutoff increases. Comparing the finite prescription against that calculation would test the most consequential remaining assumption. See [prior work and literature](related.md).

The result leaves thermalization, the origin of the incident signals, the production of a hot expanding universe and observational evidence for an extra dimension open. This is an AI-assisted research calculation with internal checks. It has not received external peer review. [Licensing](LICENSE).

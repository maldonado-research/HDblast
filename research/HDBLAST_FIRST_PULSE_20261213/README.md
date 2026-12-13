# Can the contracting shell amplify its own electric field?

**Yes, within this finite model.** The shell starts with a tiny magnetic seed and zero electric field. The incoming scalar signal is specified. The electric history follows from the coupled equations, including the quantum current that can oppose the growth. We obtain a lower bound on a sustained electric field and a separate upper bound on its importance to the shell.

[Illustrated summary](brief.pdf) · [Energy accounting](transfer.md) · [Physical context](context.md) · [Zenodo archive](https://doi.org/10.5281/zenodo.25149814)

## What grows?

Let $x,y$ be the two magnetic and electric wave coefficients, $g$ the scalar drive and $\eta$ conformal time from contact. The clocks obey $s=\lambda t_{\rm proper}$ and $d\eta=ds/\alpha$, with $\alpha$ the radius relative to its initial value. All quantities use the existing model units. Define

$$
 W(\eta)=\int_0^\eta |g|\,|x|\,d\eta',\qquad
 \tau=\inf\{\eta:W(\eta)=10^{-7}\}.
$$

$W$ adds up the magnitude of the driving term, including contributions that can cancel in the vector sum. To infer a field from $W$ one has to bound these cancellations and the current. The [current estimate](relative.md) compares each charged state to a state evolving under the same changing mass at the instantaneous kinetic momentum. It bounds the **integral** of the current, allowing the current itself to change sign. The [direction and growth argument](onset.md) then limits cancellation.

* For every split of the seed, $249000<\tau\le547000$ and $\lvert y(\tau)\rvert>3.889\times10^{-8}$. With the original [initial state and logarithmic subtraction](../HDBLAST_AFTER_CONTACT_20261213/history.md), $|y(20000)|<3.3\times10^{-15}$. The amplitude grows by a factor of more than **11 million** between those two times.
* Putting the whole seed in harmonic 12 gives $\tau\le316000$ and $|y_{12}(\tau)|>6.51\times10^{-8}$. The earlier deadline alone cannot rank the actual crossing times of two trajectories.
* After the crossing, the combined [electric impulse](delay.md) stays above 5% of its crossing magnitude for 20,000 units. The two impulses cannot both vanish for 30,000 units after crossing for any seed split, or for 37,000 on the finer grids.
* One fixed projection of $y$ stays positive for at least the last 5000 units before $\tau$. The [timing proof](window.md) gives stronger bounds on shorter intervals. The two integrated electric impulses cannot both return to zero after reaching $|y|\ge3.25\times10^{-8}$ and before or at $\eta=450000$. For the pure short seed this excludes a simultaneous reset for at least 134000 units after the crossing. The field itself could reverse earlier.

## What does it cost?

| Quantity | Result | Interpretation |
|---|---|---|
| Net scalar work on the waves $P_s=\int_0^\tau g x\cdot y\,d\eta$ | $8.74\times10^{-16}<P_s<5.401\times10^{-15}$ | Positive comoving input |
| Electric energy at the crossing | $\lvert y(\tau)\rvert^2/2>0.14P_s$ | The denominator is the work done on the waves |
| Raw excitation at canonical momenta $\lvert p\rvert\le 1$ | Mean above $6.27\times10^{-19}$ on each of the final 30 consecutive windows of length 20 | Includes reversible polarization |
| Cumulative raw electric work on charges from contact | Averaged over endpoints in the final 20 units, above $0.003P_s$ | Includes a bound on the initial energy and mass work. The subtracted sign remains open |
| Absolute modified density of both waves and the charged field divided by scalar kinetic density | Below $3\times10^{-37}$ at $\tau$. Below $1.33\times10^{-17}$ throughout $300000\le s\le .002\lambda$ | This sector cannot dominate during that late interval |

The [excitation calculation](low.md) and [energy comparison](transfer.md) distinguish instantaneous occupation, work and heat. The [impulse and mass-work calculation](masswork.md) uses its **own** $W$ and $P$ for a weighted magnetic quantity and its maximum. Neither denotes $W(\eta)$ or $P_s$ above. The [memory estimate](memory.md) gives additional control in a smaller field range. The [moving reference test](moving.md) shows why changing a subtraction coefficient during an evolution requires a new energy balance.

## Limits and reproduction

The shell is still contracting. The model retains only two positive curl harmonics on a three-sphere, 3 and 12, with either placement of maxima. We use two archived signals at two resolutions each, both contact gap conventions, $|x(0)|^2=10^{-35}$, $y(0)=0$ and $q=.303$. The [precise scope](relative.md) specifies allowed initial states and static subtractions. Each run fixes the canonical momentum cutoff between $10^8$ and $2.5\times10^{10}$, with a lower limit of $4\times10^6$ for separated maxima. Local Dirac states omit spatial transport, magnetic deflection and collisions.

These bounds do not locate the crest, establish outgoing particles or heat, give a continuum limit, or explain an observed hot Big Bang. Other wave spectra, later times and other ways of transferring energy remain open.

Keep the sibling studies together. From this directory run the following with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0.

~~~sh
python -I -B verify.py
~~~

This checks the manifest, reruns the three preceding studies and tests the numerical inequalities. The analytic reasoning is in the linked notes. Automated arithmetic checks cannot certify every mathematical step or validate a cosmological hypothesis. The [separate duration experiment](../HDBLAST_PULSE_DURATION_20261213/README.md) in the archive uses a prescribed field and has its own checks. The optional figure script **brief.py** uses Matplotlib and the displayed bounds.

Ricardo Maldonado · 13 December 2026 · [License](LICENSE)

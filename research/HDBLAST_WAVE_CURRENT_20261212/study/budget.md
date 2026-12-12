# How much energy can a long wave deliver if it pays for charged pairs?

**Conditional result.** For a wave limited to harmonics through $n=3$, with the charge, birth rule and geometry below, the combined energy density of the wave and its products stays **below $6\times10^{-16}$** through the specified arrival interval. This is over 125 million times below the smaller chosen benchmark. The argument allows the wave, the incident pulse, the reflected signal and the field speed to change. It needs no Ohmic coefficient or prescribed current history.

The argument also works with **any mixture of both helicities through harmonic 6**, with a weaker ceiling. Even reducing the required work to a fraction $h$ of our estimate can leave the chosen energy target out of reach.

| Highest allowed harmonic | Full cost | Reduced share $h$ | Ceiling with that share |
|---|---:|---:|---:|
| 3 | $6\times10^{-16}$ | $1/100$ | $6\times10^{-8}$ |
| 6 | $3\times10^{-14}$ | $1/30$ | $2.43\times10^{-8}$ |

These are upper bounds in shell density units. Both benchmarks exceed $7.5\times10^{-8}$. A smaller seed might suffice for another purpose. The shares are sensitivity tests, with no estimate of the actual production rate.

The restriction comes from two costs. A long wave can extract energy from the rolling field only as fast as its electric field builds a magnetic component. Creating charged pairs can spend energy faster than that. The [rest-energy test](birth.md) checks the earlier prescribed currents. Here we instead bound a class of possible responses that actually pay for the level energies at birth. This is a stronger assumption.

## Precisely what is assumed

- Take the first $t\le0.011$ from contact, $4.69\le a\le4.71$, $|A|=|au|\le1$, $B\le5.202\times10^9$ positive and constant. Conformal duration is at most $T=0.002346$. These are hypotheses on the **changed** trajectory. The old trajectories are numerical comparisons only.
- Take a single Abelian gauge field coupled to a charged species on the unit three-sphere with positive curl magnitude $n=3$, possibly several orthogonal patterns of that same eigenvalue. Take volume averages in the mean shell equations. Initial density is $10^{-60}$ equally split between electric and magnetic parts. No initial carrier energy. Faraday's law $X'=nY$ holds. The current may mix the retained patterns but cannot add independent energy or higher harmonics. We first give the proof for this single eigenvalue and then extend it to a band.
- Write $E_w=(|X|^2+|Y|^2)/2$ for conformal wave energy per unit sphere volume. For every prefix, the scalar work plus initial energy is
$$
W=E_{w,i}+\int B A X\cdot Y\,d\eta=E_w+D .
$$
Here $D$ is the cumulative electric work taken from the wave by the medium. Assume the combined surviving density is at most $W/a^4$. This holds for a radiation-like reservoir and also during contraction for initially empty products with mean pressure at most one third of density, no other source and no work returned from outside.
- Require $D$ on each prefix to cover the integrated energy **at creation** specified below. This follows if the polarization current pays that cost and the additional conduction work is cumulatively nonnegative. The argument does not require the instantaneous conduction power to be positive. Coherent returns of creation energy, blocking, nonlocal formation effects, altered dispersion, vacuum renormalization and a failure of this work condition are outside the estimate.

## What the assumed pair source costs

Use natural units, $q=0.303$, $m=0.000511$ GeV for one trial Dirac species. For nonnegative parallel-frame electric and magnetic invariants $\mathcal E,\mathcal B$, the vacuum mean rate in level $j$ is
$$
\Gamma_j=(2-\delta_{j0})\frac{q^2\mathcal E\mathcal B}{4\pi^2}
 \exp[-\pi(m^2+2jq\mathcal B)/(q\mathcal E)] .
$$
See [Sheng et al., Eqs. 59–60, PDF v2](https://arxiv.org/pdf/1812.01146v2). We apply the constant parallel-field formula locally. We additionally debit at least $2\sqrt{m^2+2jq\mathcal B}$ per event in the local parallel frame, assuming zero net pair momentum there at birth. A boost to the shell frame cannot reduce that total energy. This is a local on-shell prescription. The constant-field rate by itself does not prove a unique instantaneous energy cost in a changing field. The charge and mass are illustrative. There is no established coupling to electrons.

For $x=2\pi\mathcal B/\mathcal E>0$, keep $j\ge1$ and drop the rest mass only in the energy factor. The resulting production power per physical volume satisfies
$$
P\ge \frac{q^{5/2}\mathcal E^{5/2}}{4\pi^3}
 e^{-\pi m^2/(q\mathcal E)}
 \frac{2x}{\sqrt\pi}\sum_{j\ge1}\sqrt{jx}\,e^{-jx}.
$$
On $[(j-1)x,jx]$, $\sqrt{jx}e^{-jx}\ge e^{-x}\sqrt z e^{-z}$. Integration and summation bound the last factor below by $e^{-x}$. The limit at zero magnetic field follows by the Riemann integral. At zero invariant electric field we use the zero bound.

## An energy inequality on the whole sphere

Let $M=\sqrt6 M_4 L$ with scales as in [model.md](model.md). Define local dimensionless field magnitudes $y=(La)^2|\mathbf E|/M$ and $b=(La)^2|\mathbf B|/M$. Thus $\langle y^2\rangle=|Y|^2$ and $\langle b^2\rangle=|X|^2$. Use only points where $b\le0.03 y$. At those points
$$
\mathcal E\ge0.999|\mathbf E|,\qquad
\mathcal B\le|\mathbf B|,\qquad x<0.189 .
$$
These follow from the field invariants and Cauchy–Schwarz. The debit per conformal time has normalization $(La)^5P/M^2$. Set $v=0.999 y$ on those points and zero elsewhere. With the stated constants, the total required debit satisfies
$$
D\ge 5\times10^{11}(0.82)
\int\left\langle v^{5/2}e^{-d/v}\right\rangle d\eta,
\qquad d=2.6\times10^{-12}.
$$
Indeed $q^{5/2}\sqrt{M}/(4\pi^3)>5\times10^{11}$, $e^{-x}>0.82$ and $\pi m^2(4.71L)^2/(qM)<d$. Define the integrand at zero by continuity.

For a prefix of length $S\le T$, put $F^2=T\int_0^S |Y|^2d\eta$. Suppose $F$ first reaches $F_*=6\times10^{-12}$. The initial norm is $X_0=|X_i|<2.3\times10^{-29}$. Write $J(\eta)=\int_0^\eta |Y|ds$. Then $J(S)\le F_*$ and $|X|\le X_0+3J$. Consequently
$$
W\le E_{w,i}+5.202\times10^9 F_*(X_0+1.5F_*)<2.81\times10^{-13}.
$$
For the magnetic contribution, $J(\eta)^2\le\eta\int_0^S |Y|^2ds$ and the triangle inequality give
$$
T\int_0^S |X|^2d\eta\le T^2(X_0+3F_*/\sqrt2)^2.
$$
On the discarded region $y^2<b^2/0.03^2$. Thus the retained electric norm obeys
$$
T\int_0^S \langle v^2\rangle d\eta
\ge 0.999^2\left[F_*^2-\frac{T^2}{0.03^2}(X_0+3F_*/\sqrt2)^2\right]
>(0.985 F_*)^2 .
$$
Extend the integrand by zero from $S$ to $T$. The function $z^{5/4}\exp(-d/\sqrt z)$ is increasing and convex on $z\ge0$. Differentiation twice gives the positive factor $5/16+d/(2\sqrt z)+d^2/(4z)$ after removing $z^{-3/4}\exp(-d/\sqrt z)$. Jensen's inequality over time and the sphere yields
$$
D\ge 5\times10^{11}(0.82) T (0.985F_*/T)^{5/2}
\exp[-dT/(0.985F_*)]>3.05\times10^{-13}.
$$
This contradicts $D\le W$. Therefore no prefix reaches $F_*$, and the same work bound divided by $4.69^4$ gives the stated density ceiling. [budget.py](budget.py) checks the rounding with rational bounds.

## More harmonics and less work per unit volume

Let $\mathcal C$ be the signed curl on any set of orthonormal transverse modes with $2\le |{\lambda_{\mathcal C}}|\le N$. Choose the magnetic sign convention so $X'=\mathcal C Y$ and the electric equation contains $-\mathcal C X+BA X$. The curl terms cancel in the energy balance by self-adjointness. The same work identity therefore holds even with opposite helicities. The field invariants in the production law use the **sum of the fields at each point**, including interference, before taking spatial averages. Orthonormality is sufficient for the two mean squares. The initial norms and the other restrictions are unchanged.

The norm bound becomes $|X|\le X_0+N J$. In the work upper bound replace $1.5$ by $N/2$, and in the retained norm bound replace $3$ by $N$. Allow the cumulative work $D$ to cover at least a constant fraction $0<h\le1$ of the integrated full cost on every prefix. This can describe suppression of the source. It does not lower the energy of an individual on-shell particle. The retained norm factor $c_N$ and test magnitude $F_0$ below are sufficient.

| $N$ | $F_0$ | $c_N$ | Upper bound on $h^4 W$ at first hit | Required lower bound on $h^4 D$ |
|---:|---:|---:|---:|---:|
| 3 | $6\times10^{-12}$ | 0.985 | $2.81\times10^{-13}$ | $3.05\times10^{-13}$ |
| 6 | $3\times10^{-11}$ | 0.942 | $1.405\times10^{-11}$ | $1.53\times10^{-11}$ |

Test the first hit of $F_*=F_0/h^2$. Dividing the retained norm estimate by $F_*^2$ only decreases the fractional initial correction as $h$ falls. After multiplying the work bound by $h^4$ the initial terms are at most their values at $h=1$. The required work scales at least as
$$
h\,5\times10^{11}(0.82) T (c_N F_*/T)^{5/2}
\exp[-dT/(c_N F_*)] .
$$
The power of $h$ out front after substitution is $-4$ and the exponential increases as $h$ decreases. Thus the table at $h=1$ certifies the contradiction for all these shares. At all earlier times the same upper estimate holds because the work bound increases with $F$. Divide by $4.69^4 h^4$ for the density ceilings above. The exact arithmetic check in [budget.py](budget.py) checks the $h=1$ constants after rescaling.

### A test for spectra with a short-wave tail

Even the strict cutoff can be weakened for finite superpositions. It suffices that the following bound on the root mean square curl, weighted by electric energy, holds from contact to every time $S$ in the interval, with $n$ the unsigned harmonic number.
$$
\int_0^S\sum_n n^2 |Y_n|^2\,d\eta
\le N^2\int_0^S\sum_n |Y_n|^2\,d\eta .
$$
Indeed $|X(\eta)-X_i|^2\le\eta\int_0^S|\mathcal C Y|^2ds$ gives the same integrated magnetic norm bound after taking the time norm and adding back $X_i$. For work put $J_n=\int_0^S|Y_n|ds$. Integration in each harmonic, followed by Cauchy–Schwarz in time and over the spectrum, gives
$$
\int_0^S|X\cdot Y|d\eta
\le\sum_n (|X_{i,n}|J_n+nJ_n^2/2)
\le X_0 F + (T/2)\int_0^S\sum_n n|Y_n|^2 d\eta
\le X_0 F+NF^2/2 .
$$
Thus a few shorter waves do not by themselves escape the estimate. Their electric energy must give sufficient weight to high frequencies or another assumption must fail. The condition needs to be checked on the new trajectory. No unrestricted continuum limit is taken.

## Interpretation

For $N=3$ at full cost, at a handoff with $|u|\ge0.038$, the earlier small-bias energy floor for $K=1000$, $g_*=16$, $\kappa=10^{-5}$ and $\epsilon_{\max}=0.1$ exceeds $8\times10^{-15}$, above this ceiling even under full conversion. At sufficiently low speed the floor can drop below it. The bound does not decide a later climb, identify a real particle population or apply to an unrestricted gauge theory. A new charged sector would need its own transport law. High harmonics, production thresholds, screening and charge feedback that changes the source law can all matter.

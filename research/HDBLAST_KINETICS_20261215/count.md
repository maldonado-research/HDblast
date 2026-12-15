# Does the visible sector contain enough particles to be thermal?

[Study guide](README.md) · [Source counts](collisions.md) · [Interactive comparison](https://maldonado-research.github.io/HDblast/kinetics/) · [Exact checks](count.py) · [Independent quadrature](count_check.py)

**At the reference energy, even the entire supply of particles falls short of the target count.** The gap widens if only particles already scattered are available. The argument uses counts and energy alone. It also bounds the fraction of energy that must be reassigned across momenta to match the target spectrum.

## 1. A specified target

Write $n=\log a$, $a_i=1$, $h=0.01$, $K=\rho_0/m^4=160\beta/(8\pi^2)$, $1.477<\beta<1.478$. For a massless species let $k=aE/m$ and $d\nu=a^3m\,dn_{\rm phys}/\rho_0$. The comoving count is $\mathcal N=\int d\nu$ and the energy is $B=\int k\,d\nu$. Counts refer to densities or model expectations. Count particles and antiparticles positively. In this section $B$ denotes the energy being tested, which could also be all the visible energy $V$.

Use the massless ideal-gas model with 28 bosonic and 90 fermionic states and zero chemical potentials. This is the assumed relativistic particle content behind $g_*=106.75$. With $c=aT/m$ and $x=k/c$ define
$$
 f(x)=\frac{28}{e^x-1}+\frac{90}{e^x+1},\quad
 d\nu_*=\frac{c^3 x^2 f(x)}{2\pi^2 K}\,dx.
$$
The energy and count integrals give
$$
 B=\frac{\pi^2\,106.75}{30K}c^4,\quad
 \mathcal N_*=\frac{95.5\,\zeta(3)}{\pi^2K}c^3>3.883c^3,\quad
 \frac{c\mathcal N_*}{B}=\frac{30\cdot95.5\,\zeta(3)}{\pi^4\,106.75}>0.33119 .
$$
Thus $c=t_c B^{1/4}$, $0.54<t_c<0.541$. For an arbitrary spectrum this is an energy label. Only the reference spectrum has the asserted thermal interpretation. Chemical potentials, masses, interactions or different species content can change the test. Particle number here refers to counted quasiparticles in the model. It is not a conserved charge of the Standard Model.

The [previous delay calculation](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/delay.md) used **$c=0.00467$ at $h$** as a sufficient starting level for a cooling inequality. It implies neither a measured temperature nor a necessary minimum level. Here we test the stronger assumption that the processed radiation really has the corresponding gas distribution. At $\beta=1.4773856488888$ the reference gives $B=5.57943\times10^{-9}$ and $\mathcal N_*=3.95690\times10^{-7}$.

## 2. Three limits on the count

Assume initially empty visible and heavy sectors, one production shell, split kinetic energies, the normal jump without incoming pair coherence, $\eta=10^{-4}$, mass spread at most $0.1$, and the [rate and source envelopes](collisions.md) through $h$. Each heavy loss contributes at most two daughters. No process besides those counted decays raises the particle count. The estimates can also be used for any source satisfying the same explicit inequalities. They do not establish those inequalities in a general quantum field theory.

### All particles available

The cumulative supply obeys $\mathcal N\le0.00290n^2$ even before subtracting inverse events. At $h$ the thermal target therefore needs **over 1.36 times** the entire supply at $c=0.00467$. For the full visible energy $V>0.00060n^2$ we have $c>0.00845$ at $h$, so the factor exceeds **8.07**. At earlier times the full-energy requirement grows relative to supply as at least a constant times $n^{-1/2}$.

### A common first-collision rate

Let $U$ be the energy not yet processed, $B$ the energy of the processed particles, $V=U+B$, and $M$ the number still waiting. All are initially zero. All new daughters enter the waiting pool. The processed count can rise only by first entry, so $\mathcal N_{\rm proc}'\le\lambda M$. Suppose each waiting particle has the same instantaneous probability rate $\lambda$ per e-fold, independent of its momentum or species. This includes the [constant cross section example](collisions.md). It allows any nonnegative rate history satisfying
$$
 M'\le0.00580n-\lambda M,\qquad
 U'=J_+-\lambda U,\qquad B'=\lambda U-J_-,\qquad
 J_+\ge V'>0.0012n,\quad 0\le J_-\le0.24B .
$$
The two positive powers can be assigned as in [the energy routing test](routing.md). They need not separately give physical event counts. Comparing the first two equations with a common integrating factor gives $M\le(0.00580/0.0012)U$. With $Q=\int_0^n\lambda U\,du$, we have $B\le Q$ and $Q-B\le0.24n Q$ by monotonicity of $Q$. Hence the number of processed particles still available satisfies
$$
 \mathcal N_{\rm proc}\le\int_0^n\lambda M\,du
 \le\frac{0.00580}{0.0012}\frac{B}{1-0.24n}<4.85B
$$
for $B>0$. At the reference energy the thermal count exceeds this ceiling by a factor greater than **14.6**. Throughout $0<n\le h$, $B\le V<0.00072 n^2$ gives $c<0.00887$ and the factor exceeds **7.69** whenever $B>0$. Increasing a common rate cannot fix this count deficit.

### Momentum-dependent selection from isotropic two-body decays

Drop the common-rate assumption. Now require the source to be dominated **at each parent momentum** by the positive trace measure $dS_R$ of [the count calculation](collisions.md). Assume each event at parent label $y$ is an isotropic decay in the parent rest frame into two massless particles. At fixed parent energy each marginal is uniform in $k$ on an interval of width $ap=\kappa y/2$, since the momentum is affine in the rest-frame angle cosine. Superpositions of such positive sources also work. This emission convention is an additional hypothesis for mixed species.

Let $A_n(k)$ denote the cumulative number born per unit $k$ through $n$. On swept parent shells $y\ge1$ the density is bounded by $(2/\kappa)0.00290n^2$. For unswept shells include the additional marginal factor $2/(\kappa y)$ in the count estimate, so the momentum integral has weight $y$ instead of $y^2$. The thermal tail bound integrates to $\int_0^\infty y\exp[-\kappa y/(2c)]\,dy=(2c/\kappa)^2$. The unswept contribution per e-fold, including both daughters, is at most
$$
 \frac{2(0.00138)}{0.0095}\frac2\kappa\,5.7 n
 \left(\frac{2(0.541)}{\kappa}\right)^2(0.00072n^2)^{1/2}
 <0.1042 n^2 .
$$
Integrating and using $\kappa>0.99979$ gives $A_n(k)\le L=0.00615n^2$.

Until first interaction each particle keeps its comoving momentum. At that interaction count it permanently as processed, retaining its energy in the processed pool except for the inverse loss above. Already processed partners may participate. The count of first entrants is bounded by filling the lowest birth momenta first. For a given entrant count $D$ and density cap $L$, a filled interval $[0,D/L]$ has energy $D^2/(2L)$. Any other choice costs at least this much by moving weight to larger momenta. Thus for total energy $Q$ at first entry,
$$
 \mathcal N_{\rm proc}\le D\le\sqrt{2LQ}\le\sqrt{\frac{2LB}{1-0.24n}} .
$$
This allows arbitrary preference for low momenta. At $n=h$ and $c=0.00467$ it still takes over **4.75 times** the maximum processed count to make the thermal target. More generally, equilibrium under these assumptions requires $c<0.0982n$ at positive $B$. Transfer from other sectors, production of extra particles, anisotropic decays or changes in momentum before tagging require a new analysis.

## 3. Minimum change to the energy spectrum

Divide the energy measures $k\,d\nu$ and $k\,d\nu_*$ by the same $B>0$. Their total variation distance $d_E$ is one minus the mass of the common part. Equivalently it is the smallest fraction of energy that needs reassignment between comoving momenta. We sum over species first, so even a perfect match of these spectra would leave other tests of equilibrium.

For any positive count ceiling $M_0$ put $r=c M_0/B$. At any cut $z>0$, weight the common particle measure with $k\le cz+(k-cz)_+$. The first term costs at most $cz M_0$ and the excess can use at most the target tail. Therefore
$$
 d_E\ge 1-zr-\frac{\int_z^\infty(x-z)x^2f(x)\,dx}{106.75\pi^4/15}.
$$
If the count ceiling is below the required count, the optimum removes the lowest momenta until the remaining thermal count is exactly $M_0$. This follows by differentiating in $z$. The bound is sharp as an infimum if momentum is unrestricted and count is the only constraint. Remove slightly more than the minimizing interval, then restore the missing energy in an arbitrarily hard component using the small count left over. If the ceiling exceeds the target count, zero distance is allowed by this test.

| Which particles may supply the energy? | Energy tested | Required count / ceiling, lower bound | Minimum energy reassignment, lower bound |
|---|---|---:|---:|
| All emitted particles | $c=0.00467$ | 1.36 | 10.4% |
| All emitted particles | Entire $V(h)$ | 8.07 | 73.6% |
| First collisions, common rate | $c=0.00467$ | 14.6 | 83.6% |
| First collisions, isotropic births with arbitrary selection | $c=0.00467$ | 4.75 | 60.4% |

These rounded bounds hold uniformly in the quoted $\beta$ interval. [The chart data](kinetics.csv) use the single stated $\beta$. Every row tests a hypothetical energy at $h$. The two displayed count ceilings are separate comparisons. If both apply use the smaller ceiling. The isotropic-birth comparison has its own assumptions.

## 4. What would particle production need to do?

Suppose the same source ceiling holds with an additional net number source bounded above by $\nu(n)$ times the existing number per unit $n$. Assume $0\le\nu(n)\le\Lambda$. The integrating factor for $\mathcal N'\le0.00580n+\Lambda\mathcal N$ gives, with $z=\Lambda h$,
$$
 \frac{\mathcal N(h)}{0.00290h^2}\le
 \frac{2(e^z-1-z)}{z^2}
$$
with limit one at zero. Thus a uniform ceiling of **86.6 times the Hubble rate** on this per-particle contribution is insufficient at the reference energy. A ceiling of 444 times the Hubble rate is insufficient for the full visible energy at $h$. These are necessary peak-rate tests, not rates predicted by the theory. They assume the same source history constraints survive the added processes.

If the extra source acts only on processed particles and is bounded by $\nu(n)\mathcal N_{\rm proc}(n)$, the final processed number is at most the cumulative first entrants times $\exp(\int_0^h\nu\,dn)$. Keeping the same entrant and energy bounds at the reference level requires $\int\nu\,dn>2.68$ for the common rate or $>1.55$ for isotropic births with arbitrary selection. None of these tests guarantees kinetic equilibration. They can be evaded if the extra source changes the original emission or energy bounds.

## 5. Verification

Run **python3 -I -B count.py** and **python3 -I -B count_check.py**. The first script uses rational bounds for the proof. It brackets $\pi$ by Machin's formula and $\zeta(3)$ with 500 terms and upper and lower tail integrals. It chooses a trial cut numerically, then bounds the tail integral at that cut using
$$
 \sum_{j\ge1}[28+90(-1)^{j+1}]e^{-jz}
 \left(\frac{z^2}{j^2}+\frac{4z}{j^3}+\frac6{j^4}\right).
$$
A geometric remainder bounds omitted absolute terms using the first omitted polynomial factor. The cut need not be optimal. Only the distance columns use downward rounding as certified lower bounds. The energy and count columns are nominal floating-point values.

The second script performs independent momentum quadrature with two meshes, removing the lowest momenta first. Across 581 rows and two ceilings the numerical infima agree with all printed bounds within $10^{-6}$ in absolute fraction in the reported run. The spectral test compares model distributions. It does not use cosmological observations.

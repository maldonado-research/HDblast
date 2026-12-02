# A local energy limit for a whole class of shell expansion histories

How much could changing the expansion alone help the later-forming particles? We allow *any* expanding radius history starting at that launch's measured formation radius. We also allow any elastic collisions, any birth timings consistent with the neutral supply and its maximum decay width, and any time profile or orientation of the incident wave with the stated integrated intensity. The inequality does not require solving for a particular $a(t)$. It applies after formation on the constant-coupling branch, over the same 0.798375 proper-time units used for the particle runs. [Calculation](check.py) · [Results at each resolution](results.json)

## Local conservation and bounded current

Work in the shell rest frame. Write $U=K(|E|^2+|B|^2)/2$ for local electromagnetic energy density, $k$ for the charged gas kinetic energy density, and $p$ for one third of the gas spatial stress trace. The physical inward wave is $I$, the outward wave is $O=E-I$, and $J$ is the physical vector current. Let $D$ be the comoving rest content produced in daughters, with $D(0)=0$. Creating rest content $dD$ at recoil factor $R$ injects kinetic energy density $db=(R-1)dD/a^3$. The expanding-shell matter equations give

$$
\dot U+4HU=2|I|^2-2|O|^2-J\cdot E,\qquad
\dot k+3H(k+p)=\dot b+J\cdot E .
$$

Pressure need not be isotropic for the trace to give this work on an isotropically expanding volume. For massive particles with nonnegative weights, $k\le3p\le2k$. This follows by writing $|\mathbf p|^2/\gamma=(\gamma-1)(1+1/\gamma)$ for each particle in rest-mass units. The bound on the total charge current is $|J|\le |Q|D/a^3$ in the same units.

The conserved neutral rest inventory $Y_0$ gives $D(t)\le Y_0(1-e^{-gt})$, because the decay rate times the angular acceptance never exceeds $g=40R_{\max}(1-R_{\max}^{-2})^{3/2}$. Here $R_{\max}=1.05$. The value of the initial inventory comes from the parent solution. The rising driver potential branch fixes $K=2.54$ and the modeled decay supplies the only new charged matter. [Neutral source model](../matter/)

For an expanding shell $a\ge a_0$, define the following upper bounds over duration $T$:

$$
B= (R_{\max}-1)Y_0(1-e^{-gT})/a_0^3,\quad
Z=\tfrac12 (|Q|Y_0/a_0^3)^2 \int_0^T(1-e^{-gt})^2dt,\quad F=2\int_0^T|I|^2dt .
$$

These are **local density** units for $B$ and $F$. Earlier HDblast studies also use the conformal energy $a^4\rho$ and a comoving wave fluence; quantities in those two conventions require the appropriate powers of the time-dependent radius. The code evaluates the local fluence exactly up to roundoff for the linear interpolant of the three physical wave components. Define $S=U_0+F+B$. At any time in the interval, energy conservation and positive expansion work imply $k+U+2\int |O|^2dt\le S$. Since $E=I+O$, integral Cauchy–Schwarz applied to the current work gives a second necessary inequality,

$$
k\le B+\sqrt{ZF}+\sqrt{Z(S-k)} .
$$

Solving the scalar inequality gives an upper limit on $k$ valid throughout the interval. We used full-duration upper bounds for the positive cumulative inputs, so this limit also covers changes to the birth times, the rate of expansion, and the time at which the density peaks.

## Allowing intervals of contraction

Let $L(t)=\int_0^t\max(-H,0)dt$ be the accumulated logarithmic contraction. This ignores expansion episodes when adding up shrinkage. If $L(t)\le\ell$, multiply both energy equations by $w(t)=e^{-5L(t)}$. Expansion and contraction then give a nonpositive net contribution to the growth of the weighted energies because $3(k+p)\le5k$ and $4U\le5U$. The local radius obeys $a\ge a_0 e^{-L}$. Therefore $w\,db\le(R_{\max}-1)dD/a_0^3$, the weighted incident fluence is bounded by $F$, and the weighted current obeys $\sqrt{w}|J|\le e^{\ell/2}|Q|D/a_0^3$. The same inequality applies to $wk$ with $Z$ replaced by $e^\ell Z$. Multiplication of its upper bound by $e^{5\ell}$ then bounds the maximum physical $k$. A separate check uses the sum of field and rest-inclusive gas energy, for which $3(\rho+p)\le4\rho$; its growth is controlled by $e^{4\ell}$. For that weight the current-squared bound is $e^{2\ell}Z$, and birth input includes recoil and rest energy, bounded by $R_{\max}Y_0(1-e^{-gT})/a_0^3$. Both the energy-only and the current-and-radiation inequality apply to this rest-inclusive energy. The code takes the smaller of the applicable bounds.

We invert these monotone ceilings two ways. Holding the original local incident fluence fixed gives a minimum $\ell$ below which reaching the target is impossible. The quantity $1-e^{-\ell}$ is the radius decrease for an equivalent single contraction. With several contractions it need not equal the net radius change. Holding $\ell=0$ instead gives a minimum required incident fluence. If an extra wave is added to the specified wave, the triangle inequality gives a minimum fluence of $(\sqrt{F_{\rm required}}-\sqrt{F_{\rm specified}})^2$ for that additional component, allowing favorable interference. These thresholds are necessary conditions. Crossing them does not construct a successful trajectory.

| Stronger launch at first formation | Upper $k$ on any noncontracting shell | Earlier original-launch endpoint $k$ | Minimum equivalent accumulated shrinkage to allow target, same incident fluence |
|---|---:|---:|---:|
| Native radial grid | 0.011566 | 0.018910 | 10.6% |
| Doubled | 0.008397 | 0.019000 | 17.0% |
| Quadrupled | 0.008055 | 0.019018 | 17.8% |

The bounds are numerical evaluations of analytic inequalities using the recorded formation data. The conservative limits are rounded upward and the minimum shrinkages in the table are rounded downward. The target is the original launch's published fixed-history endpoint, used as a common reference. These limits permit a changing radius, and are correspondingly looser than the earlier bounds that use one particular trajectory throughout. An incident wave emerging from an altered bulk geometry must be tested against the assumed fluence. A changing gauge coupling, a new energy source, or additional charged species outside the specified rest inventory would change the energy equations. [Earlier fixed-history bounds](../../HDBLAST_POSTBIRTH_RETURN_20261202/budget/) · [Earlier original-launch particle sample](../../HDBLAST_POSTBIRTH_LAUNCH_20261202/particles/)

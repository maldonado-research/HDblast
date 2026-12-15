# How much radiation can become visible?

[Explore the numbers](https://maldonado-research.github.io/HDblast/thermal-bath/)

There are two distinct questions. Could a hot hidden fluid **itself** become visible radiation without other energy or entropy reservoirs? Could the remaining scalar instead **heat new visible radiation** while the earlier fluid redshifts away? The two mechanisms have different answers.

## 1. Entropy cost of direct conversion

Use the [leading charged equation of state](bath.md) with fixed normalization $C$ and squared charge $t$. Assume local thermodynamics, negligible interactions between final fluids, no bulk or gravitational entropy sink and negligible curvature corrections within each thermodynamic cell. The Euler relation gives $Ts=4\rho/3-\mu n$. Since $3\mu n/(4\rho)=3t/(1+2t)$,

$$
 s=\frac{4}{3}\left(\frac{3\pi^4 C}{2}\right)^{1/4}
 \frac{\rho^{3/4}}{(1+2t)^{3/4}},\qquad
 \frac{g_s}{g_\rho}=\frac{1-t}{1+2t}.
$$

These are thermal entropies. The [earlier D-Blast shell instanton](https://github.com/maldonado-research/HDblast/blob/0e43eeb706d1e035612faff623dc52ddd73b826b/hdblast/checkpoints/2026-09-16_chat09_shell-dynamics/HDBLAST_CHAT9_SHELL_DYNAMICS_20260916/instanton_orchestrator/SHELL_INSTANTON_ENTROPY_IDENTITY.md) concerns a horizon area for static caps. Its entropy cannot simply be added here. The distinction between a conserved reference density and actual evolving plasma entropy also enters the [DMDE source study](https://github.com/maldonado-research/dmde-research/blob/34c6347fab1018f9e4bd707c5270270bbabe5ba6/research/rounds/2026-10-02-source-adapter-preflight/README.md).

Define $\mathcal E=a^4\rho$, the energy density scaled to remove radiation redshift. Thermal entropy in a fixed comoving volume is proportional to $\mathcal E^{3/4}$ at fixed charge parameter. Let $R=\mathcal E_{\rm out}/\mathcal E_{\rm in}$ for the total fluids, and $f$ be the fraction of final radiation energy in the visible sector. Give it $g_v=106.75$ relativistic degrees of freedom and assume zero chemical potentials. Permit the remaining sector to discharge completely into its neutral state with the same $C$. This maximizes its available entropy at that energy. Further charge restrictions could lower the maximum.

Nondecreasing entropy requires

$$
 R^{3/4}\big[\gamma f^{3/4}+(1-f)^{3/4}\big]\ge(1+2t)^{-3/4},
 \quad \gamma=\left(\frac{g_v}{45\pi^2 C}\right)^{1/4}.
$$

This is necessary, with no assertion that the required transfer is dynamically possible. For conserved radiation energy $R=1$ the left side peaks at $f=\gamma^4/(1+\gamma^4)$ and falls strictly thereafter. Solve for the upper allowed fraction on that branch, taking 1 if allowed.

Suppose $M_{5s}/k_s\ge10$, hence $C\ge1000$. Raising $C$ can only decrease the allowed maximum. Increasing $t$ relaxes the condition. Even granting the algebraic limit $t\to1$ at $C=1000$ gives **$f\le.76570$**. We use the limit as a generous upper envelope of the leading equations. The near-extremal state itself is outside the assumed controlled expansion.

For $f=1$ the required growth is $R\ge \gamma^{-4/3}/(1+2t)\ge5.361$. At constant $R=1$ a full transfer would require $C\le27g_v/(45\pi^2)=6.49$ or smaller. Pure radiation expansion does not increase $R$. For a closed collection of homogeneous components $\ln R=\int(1-3p_{\rm tot}/\rho_{\rm tot})d\ln a$. A pressureless phase would need at least 1.679 e-folds in the most generous limit, assuming no additional constraints on the intermediate storage of entropy. A phase change, external source or other reservoir would require new accounting.

## 2. Translate the residual into extra radiation

Assume the hidden remainder redshifts as radiation without subsequent heating. Standard visible entropy conservation from $g_v$ to $g_d=10.75$ at idealized neutrino decoupling gives

$$
 \Delta N_{\rm eff}=B_\nu\frac{1-f}{f},\qquad
 B_\nu=\frac47 g_d\left(\frac{g_d}{g_v}\right)^{1/3}=2.85792 .
$$

The factor uses $7/4$ relativistic degrees of freedom in one neutrino flavor including the antiparticle. With $R=1$, $C\ge1000$, the [conversion bound](entropy.csv) implies **$\Delta N_{\rm eff}\ge.87453$**. This is an energy-equivalent contribution. [A recent analysis of elemental abundances, CMB and BAO](https://arxiv.org/abs/2603.13226) reports a 95% limit of .107 on excess radiation under its own assumptions. Interacting and free-streaming radiation have different perturbations. A likelihood for the actual sector, its decoupling and its changes of state would be needed before interpreting the comparison statistically.

## 3. Direct new heat to visible matter

Keep the old flat background, including its constant $g$. Until a prescribed time $b$, the extra fluid is all hidden. At $b$ let it decouple and direct all subsequent scalar heating to a second fluid with the same radiation pressure and no initial energy. Both redshift alike. The homogeneous total stress remains exactly the one used in the earlier calculation. No pre-existing hidden entropy needs to disappear.

At the old radiation cut $c$, the hidden fraction is

$$
 \beta_b=\frac{w_b a_b^4}{w_c a_c^4},\qquad
 \frac{d\beta_b}{d\tau_{\rm model}}=\frac{a_b^4g u_b^2}{w_c a_c^4}\ge0 .
$$

For target $d$ the latest change has $\beta_b=d/(d+B_\nu)$. [The solver](exit_test.py) finds this instant and independently integrates the visible heating source from there to the cut. In [24 checks](switch.csv) the integrated fraction agrees with $1-\beta_b$ to better than two parts per million in absolute fraction. The original four input 0 backgrounds at match 7 are used. Times below are in e-folds relative to the end of accelerated expansion.

| Drag | If heating changes at the end, $\Delta N_{\rm eff}$ | Latest change for trial $d=.2$ |
|---:|---:|---:|
| .01 | .256 | −.055 |
| .03 | .521 | −.234 |
| .10 | .592 | −.318 |
| .30 | .590 | −.331 |

The .2 target illustrates timing sensitivity. It is not a confidence limit. At this target the hidden fraction is .06540. For fixed $L$ the visible temperature, today's inferred radius and the comoving pivot label each acquire a factor $(1-\beta_b)^{1/4}$ relative to the fully visible case. The magnitude of inferred curvature increases by $(1-\beta_b)^{-1/2}$. The [new power comparison](refit.md) includes this change.

The step in coupling is imposed by hand. An action producing it would have to explain the branching fractions, equilibration, perturbations on the switching hypersurface and any remaining relative density fluctuations. The [dynamical comparison](evolve.md) uses a different exit with instantaneous conversion of the remaining scalar at the acceleration endpoint.

## 4. Can pooling the scalar and fluid energies rescue the strongest drag?

We can relax the assumption in the [new evolving model](evolve.md) that the field decays entirely into visible particles while the old radiation decouples. Allow any instantaneous redistribution at the same endpoint of acceleration. Let $\beta$ be the pre-decay fraction of the **total** energy in the charged bath, $t_e$ its squared charge, and assign the coherent scalar negligible initial entropy. Use the same final species and allow complete discharge. There is no other entropy sink. Since the full energy is available, $R=1/\beta$ in section 1. Thus

$$
 \beta\le (1+2t_e)\left[\gamma f^{3/4}+(1-f)^{3/4}\right]^{4/3}.
$$

For a target $\Delta N_{\rm eff}\le d$, set $f_d=B_\nu/(B_\nu+d)$. For $f_d$ above the entropy maximum's location, the right side is decreasing for every $f\ge f_d$. A necessary condition on the state **before** decay follows directly,

$$
 \boxed{\beta\le\beta_{\max}(d)=
 (1+2t_e)\frac{[\gamma+(d/B_\nu)^{3/4}]^{4/3}}{1+d/B_\nu}.}
$$

This test needs no branching ratio. We compare it to a separate numerical root for the largest visible share, and re-evaluate the original entropy inequality in neutrino units. For the four original input 0 histories at $C=1000$ the [results](remap.csv) are

| Initial drag | Bath share at exit | Largest bath share for $d=.2$ | Lower bound on extra radiation | With only the scalar heating visible matter |
|---:|---:|---:|---:|---:|
| .01 | .01144 | .19629 | 0 | .03307 |
| .03 | .03288 | .19660 | 0 | .09715 |
| .10 | .09547 | .19756 | .01511 | .30163 |
| .30 | .20890 | .19966 | .22053 | .75467 |

**In all five histories with initial drag .30, no instantaneous energy split reaches the trial target .2.** The lower bounds range from .22053 to .22482. At the same endpoint and species content, increasing the radiation budget by at least 4.63% to 5.58% would be necessary to reach .2, assuming the added energy carries no entropy. This is the ratio $\beta/\beta_{\max}$ minus one. It does not identify a source for such an increase. At drag .10 the three bounds range from .01511 to .01704. A zero floor means only that entropy by itself permits full conversion.

[The calculation](affinity.py) also relocates the reference crossing at the upper visible share $f_{\max}$ by increasing the log comoving harmonic by $\tfrac14\ln[f_{\max}/(1-\beta)]$. For the original .30 case the remaining expansion changes from 56.234 to 56.194 e-folds. The columns beginning with **joint** use this optimistic split. The unprefixed pivot values use the decoupled scenario. **growth_point2** gives the multiplicative budget needed to satisfy entropy at .2, bounded below by one.

These restrictions depend on the leading equation of state, the assumed entropy accounting, the time of decay and the selected thermal normalization. A phase transition, prolonged decay, extra entropy reservoir or a different history can change them. The target .2 is illustrative throughout.

## 5. Sensitivity to the initial charge and coupling

The baseline $q_0=1/3$ was chosen for illustration. To test how much it matters, repeat the five strongest-drag histories with seven other initial charges. Fix the length, initial scalar state, radiation energy density, $C=1000$, $r_J=1$ and $Q_0$. This requires changing the coupling scale at the same time. The [thermal relations](bath.md) imply

$$
 \frac{F_\phi(q_0)}{F_\phi(1/3)}
 =\sqrt{\frac{G(q_0^2)}{G(1/9)}},\qquad
 G(t)=\frac{t}{(1+2t)^{3/2}}.
$$

Thus the rows represent different choices of microscopic parameters. Within each history $F_\phi$ is constant. The [solver](affinity.py) checks the ratio using the initial temperature and force normalization. It evolves the charge, locates the end of acceleration and the reference crossing, then computes the entropy bound. The reversal check continues along the alternative trajectory with no decay. Both integrations are repeated for each row.

| $q_0$ | Relative $F_\phi$ | Minimum $\Delta N_{\rm eff}$ with redistribution | $\Delta N_{\rm eff}$ with decoupling | $T_*/H_{\rm phys,*}$ at maximum visible share |
|---:|---:|---:|---:|---:|
| 1/3 | 1.000 | .22053–.22482 | .75467–.76360 | 7.482–7.512 |
| .350 | 1.036 | .20837–.21248 | .75191–.76080 | 7.353–7.382 |
| .375 | 1.086 | .19032–.19415 | .74752–.75634 | 7.150–7.178 |
| .400 | 1.133 | .17263–.17619 | .74284–.75159 | 6.938–6.965 |
| .450 | 1.216 | .13877–.14184 | .73257–.74118 | 6.487–6.512 |
| .500 | 1.286 | .10757–.11018 | .72109–.72955 | 6.004–6.027 |
| .550 | 1.345 | .07951–.08171 | .70836–.71667 | 5.493–5.514 |
| .600 | 1.393 | .05489–.05670 | .69431–.70247 | 4.957–4.976 |

The ranges span the five histories at each setting. See [baseline](remap.csv) and [35 variations](variation.csv). The latter uses the same column definitions plus **q_initial** and **F_relative**. No interpolation between samples or monotonicity theorem is assumed.

**The .2 target separates two different physical problems.** At .350 the initial state still requires too much final entropy for the target under the assumed species content. At .375 the entropy test permits the target, but leaving the bath isolated gives over .74 extra units. A process must actually remove charge and transfer most of the hidden energy. At .550 even a trial target of .10 is permitted by the entropy inequality. The price in these examples is a lower temperature relative to the expansion rate.

Why does the bound change so much? In the original history, raising $q_0$ from 1/3 to .55 changes the bath energy share from .209 to .199, while $t_e$ rises from .142 to .418. In the formula in section 4 the entropy demand depends on $\beta/(1+2t_e)$. The change in charge accounts for most of its reduction. The ability to discharge into a neutral final state is essential to this optimistic comparison. No kinetics or new entropy sink has been supplied. If the charge stays trapped, the bound can be much stronger.

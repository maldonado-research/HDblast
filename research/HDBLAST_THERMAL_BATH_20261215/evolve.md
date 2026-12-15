# Following the energy and the charge together

**Changing the force law changes which early wavelength corresponds to today's reference scale.** We first start two candidate laws at the old crossing and compare their expansion. Then we start the second law earlier and locate the crossing again. Both are homogeneous model experiments. Neither is a derivation of the time-dependent quantum bath from a five-dimensional gravitational solution.

## 1. A relation that can be tested away from steady state

Take $N=\ln(a/a_{\rm start})$, $H=H_{\rm phys}L$, $t=q^2$, and use a prime for $d/dN$. In equations with physical rates, dots denote physical proper time. The [leading charged equilibrium relations](bath.md) imply

$$
 \frac{\gamma_b}{H_{\rm phys}}=\frac{9 n^2}{4 F_\phi^2\rho}=3Q,
 \qquad \frac{Q}{Q_0}=\sqrt{\frac{w}{w_0}}\,\frac{G(t)}{G(t_0)},
 \qquad G(t)=\frac{t}{(1+2t)^{3/2}}.
$$

Promote these algebraic relations to an instantaneous law with fixed parameters and assume that the bath is the whole added radiation fluid. The physical force on the canonical scalar is $-J$. Define

$$
 \dot\rho+4H_{\rm phys}\rho=\dot\Phi J,\qquad
 \dot n+3H_{\rm phys}n=F_\phi J,\qquad
 x=\frac{3n\dot\Phi}{4F_\phi\rho}=\frac{\sqrt{3Q}\,u}{2\sqrt w},\qquad
 h=\frac{F_\phi J}{3H_{\rm phys}n}.
$$

With positive $n$ these choices conserve total scalar and radiation energy including the usual expansion work. Charge is supplied by the source. In the [flat comparison model](bath.md) the equations become

$$
 z'=-mu/H,\quad
 u'=mz/H-3u-2\sqrt{3Qw}\,h,\quad
 (\ln w)'=4(xh-1),\quad
 (\ln Q)'=6h-4xh-2 .
$$

The Friedmann constraint is $H^2=z^2+u^2+2w$. Differentiating it gives $(H^2)'=-6u^2-8w$, with no remaining exchange term. In particular $(\ln G)'=6h(1-x)$. Steady injection occurs at $x=h=1$.

## 2. A monotone quantity and a thermodynamic problem

The first candidate takes $J=\gamma_b\dot\Phi$ or $h=x$. It has an exact identity,

$$
 \boxed{\frac{d}{dN}\ln(Q w^{1/4})=-3(x-1)^2\le0.}
$$

Temperature and charge can vary. The identity requires the specified constitutive and balance laws and positive $Q,w$. It follows by adding one quarter of the density equation to the equation for $\ln Q$. For instance, nearly steady $w$ and $x\simeq1$ favor nearly constant $Q$, which makes the drag decrease with $H$. [The first integration](evolve.py) checks the integrated square against the log change at every stored time and compares it with [direct evolution of energy and charge in proper time](proper.py).

There is a separate entropy condition. From the Gibbs and Euler relations with the [bath chemical potential](charge.md),

$$
 y=\frac{3\mu n}{4\rho}=\frac{3t}{1+2t},\qquad
 T(\dot s+3H_{\rm phys}s)=(\dot\Phi-F_\phi\mu)J,\qquad
 (\ln(a^3s))'=3h\frac{x-y}{1-y}.
$$

Here $s$ is thermodynamic entropy density. For $h=x$ this last rate is negative whenever $0<x<y$. A continuous approach to the first field reversal with nonzero charge must enter that region if the law remains regular. Alternatively, the formal charge limit can be reached earlier. A coherent scalar with no other entropy reservoir and a locally equilibrated bath cannot use this prescription unchanged through reversal.

## 3. A candidate force driven by chemical affinity

Choose a positive mobility multiplying the difference between applied and internal chemical drive. Normalize it to agree with the first candidate at $x=1$,

$$
 J=\frac{\gamma_b}{1-y}(\dot\Phi-F_\phi\mu),\qquad
 h=\frac{x-y}{1-y}.
$$

This particular normalization is a modeling choice. The linear dependence on the thermodynamic force is motivated by irreversible thermodynamics. Now

$$
 \boxed{(\ln(a^3s))'=3h^2,\qquad (\ln t)'=6h(1-h).}
$$

The second identity follows from $(\ln G)'=6h(1-x)$. The new law allows energy to flow back toward the field while chemical free energy decreases. At zero field velocity it can still exert a finite force. In this law $\gamma_b$ sets a coefficient, and the actual force divided by velocity can differ substantially. The monotone identity in section 2 applies only to the first candidate.

For fixed bath state the new mobility is $\gamma_b/(1-y)$. At $q=1/3$ it is $11/8$ times $\gamma_b$. Even a local classical fluctuation–dissipation approximation would have to reconsider the noise strength. The driven state could have additional correlations. We compute no scalar spectrum for this new law.

## 4. Tests starting at the earlier reference crossing

Start at the eight primary crossing states from the [previous study](../HDBLAST_SCALAR_POWER_20261214/calibration.csv), using each original background and length. Set $Q_0=g/(3H_0)$ and for the second candidate $q_0=1/3$. The charge sets the interaction normalization given the density. The minimal and thermal labels only identify the old background slices. End accelerated expansion at $z^2=2u^2+2w$. Separately continue the second candidate until $u$ first reaches zero.

| Old drag | Original e-folds left | First law | Chemical affinity | First zero of $u$ with affinity |
|---:|---:|---:|---:|---:|
| .01 | 57.251 | 55.881 | 55.879 | 56.622 |
| .03 | 56.984 | 52.993 | 52.988 | 53.730 |
| .10 | 56.731 | 45.335 | 45.314 | 46.051 |
| .30 | 56.440 | 35.134 | 35.048 | 35.769 |

These rows use the minimal labels. [First law results](evolve.csv) include the maximum resolved growth of $G$ and the corresponding upper limit on initial squared charge. A real charged realization requires an initial value below that limit. The column giving the [thermal fluctuation floor](transport.md) is a separate test. [Affinity results](affinity.csv) check entropy against $3N+\tfrac34\ln[(w/w_0)(1+2t_0)/(1+2t)]$. [Two](affinity.py) [solvers](onsager_check.py) use different times and state variables. They agree to better than $10^{-7}$ relatively on both event times in e-folds, both charges and the final log entropy change.

For the scale columns we instead stop at the acceleration endpoint and convert the remaining scalar energy density $w_{\rm vis}=(z^2+u^2)/2$ immediately to visible radiation. The already produced hidden radiation decouples. The continuation to field reversal and this instantaneous exit are **alternative futures**. Use the [entropy mapping](exit.md). The shift from the old log radius today is

$$
 \ln(R_{\rm old}/R_{\rm new})
 =\ln(a_{\rm old,cut}/a_{\rm end})+\tfrac14\ln(w_{\rm old,cut}/w_{\rm vis}).
$$

At fixed length the same comoving harmonic now corresponds to .05 times this radius ratio in inverse Mpc. For the minimal .30 affinity case this gives about $5.83\times10^7$ per Mpc. The old reference mode is no longer the CMB pivot under this history.

## 5. Starting at the shell match and locating the pivot again

To avoid choosing a change of force at today's reference crossing, start the second law directly at the later $n_{\rm match}=7$ shell slice. Preserve $z,u,w$ there. Specify $t_0=1/9$, choose $Q_0$ from the earlier drag coefficient, and keep each length from the earlier minimal fit. We use $C=1000$, $r_J=1$ as an illustration for temperature. These are imposed initial data. No mechanism for preparing the charge at the match has been given.

Compute today's radius under the sudden exit described above. Locate $k_*=.05$ per Mpc by $aH=k_*R_{\rm new}$ on the new history. All ten cases have a crossing. The [remapped rows](remap.csv) include the two numerical integrations through reversal as checks of the unconverted dynamics. The scale mapping uses the earlier endpoint.

| Initial coefficient | Match to end | Pivot to end | $T_*/H_{\rm phys,*}$ | Hidden contribution $\Delta N_{\rm eff}$ |
|---:|---:|---:|---:|---:|
| .01 | 90.55 | 57.32 | 1.13 | .033 |
| .03 | 94.68 | 57.01 | 2.03 | .097 |
| .10 | 109.05 | 56.58 | 4.13 | .302 |
| .30 | 149.70 | 56.23 | 7.48 | .755 |

These are the original input 0 rows. Six other rows start with the [modified pulses](../HDBLAST_SCALAR_POWER_20261214/joint.md). The stored maximum of $\alpha$ and of $\kappa_h/\kappa_{h,0}$ uses sampled integration points. With a separate scale $k_s=12\kappa_{h,0}$, all ten pass the illustrative scale comparisons on these samples. The smallest $F_\phi/\kappa_{h,0}$ exceeds 16. These scale checks alone do not guarantee that the driven bath follows equilibrium. In particular $\alpha$ reaches about .178 at the weakest drag. Rapid field changes near the end and the exit assumption need independent treatment.

The column $r_{\rm reference}=2H_*^2/(\pi^2\ell^2 A_{\rm reference})$ uses a **specified** denominator of $2.1\times10^{-9}$. It is only a tensor amplitude expressed relative to the observed scalar reference. Inferring a tensor-to-scalar prediction requires a new calculation of the scalar, charge, radiation and gravitational perturbations. The present length choices fit the earlier model only.

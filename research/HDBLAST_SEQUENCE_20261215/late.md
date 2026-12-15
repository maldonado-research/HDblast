# An empty band at late times

[Study guide](README.md) · [Background code](late.py) · [Spinor test](late_probe.py) · [360 comparisons](late.csv)

**A narrow resonance can still have too few empty states.** In this control, when the expansion rate reaches the nominal vacuum width, a constant-width prescription puts 1.938–1.951 times the available energy capacity into a free Dirac gas. A model that follows empty states as expansion brings them through resonance instead fills about 84% of the capacity. Equality of the scalar and total radiation densities then occurs when the expansion rate is about 39% of the nominal width.

These are results for a separate late scenario. **No early particle population is used.** A link to the earlier bursts would require propagating the occupied modes, the expansion and the field through the transition between regimes. Adding two emission rates for the same particles would risk counting the same energy twice.

## 1. A reference background

Take the 40 [first zeros](../HDBLAST_CROSSING_20261215/crossings.csv) at prior drag 0.30. Use the [kinetic units](../HDBLAST_CROSSING_20261215/kinetic.md) with densities divided by $3M^2m^2$, $M$ the reduced Planck mass and $m$ the scalar mass. Let $y=H/m$ and $g=\Gamma_0/m=5.1\times10^{-7}$, with $\Gamma_0$ the scalar's vacuum decay width to massless fermions. Use $N=160$ identical Dirac species with $h^2=8\pi g/N$, as in the [weak coupling test](../HDBLAST_CROSSING_20261215/cap.md).

Start from $S=0$, $U=U_*$ before any particle production. Let $x$ be the scale factor relative to that instant, $w$ the initial hidden density and $E=S^2+U^2$ the scalar density. With time in units of $1/m$, integrate

$$
 S'=U,\qquad U'=-S-3yU,\qquad x'=xy,\qquad y^2=E+w/x^4
$$

through zero number 65. From there set $E=J_{65}/x^3$ with $J_{65}=x_{65}^3E_{65}$. This pressureless approximation conserves density at matching. The prior [oscillatory energy bounds](../HDBLAST_DISCHARGE_20261215/delayed.md) at zero damping and $SU=0$ bracket the subsequent free $x^3E$ between $J_{65}/(1+3y_{65}/2)$ and $J_{65}/(1-3y_{65}/2)$.

Switch on production when $H_i/\Gamma_0=20,50$ or $100$ with an empty gas. This is an imposed initial condition. The three onsets give $h\Phi_{\rm amp}/m$ near 0.01385, 0.03462 and 0.06922, where $\Phi_{\rm amp}=\sqrt6 M\sqrt E$ is the field envelope in the oscillation average. From this point use $a=x/x_i$, $n=\ln a$, $W=w/x_i^4$ and $R$ for the daughter density. Assume $R$ redshifts as freely streaming massless radiation between production events. Since the envelope falls at least as fast as $a^{-3/2}$ while momentum falls as $a^{-1}$, the ratio of envelope mass to momentum for a newly created particle is largest at emission. We neglect the small mass in the gas stress.

## 2. How the decay rate emerges

For physical momentum $p$, use the two-level spinor Hamiltonian $p\sigma_z+h\Phi_{\rm amp}\cos(mt+\varphi)\sigma_x$, related by a basis rotation to the [earlier mode equation](../HDBLAST_CROSSING_20261215/mode.md). The matrices are Pauli matrices. In a frame rotating at $m/2$, the near-resonance Hamiltonian after dropping the term oscillating at $2m$ is

$$
 (p-m/2)\sigma_z+\tfrac12 h\Phi_{\rm amp}\sigma_x.
$$

Each comoving mode passes once through $p=m/2$. Since $dp/dt=-Hp$, the magnitude of the linear detuning slope there is $Hm/2$. The Landau–Zener probability for a transition from an empty mode, with amplitude and slope frozen locally, is

$$
 P_{\rm sweep}=1-\exp(-\tau),\qquad
 \tau=\frac{\pi h^2\Phi_{\rm amp}^2}{2mH}
     =\frac{g E}{b y},\qquad
 b=\frac{N}{24\pi^2}\left(\frac mM\right)^2.
$$

This uses a local linear passage and the rotating-wave approximation. The conditions $H/m\ll1$ and $h\Phi_{\rm amp}/m\ll1$ do not ensure $\tau\ll1$. A slow sweep gives the interaction more time. For the linear two-level formula and its domain see [Ashhab, Ilinskaya and Shevchenko](https://arxiv.org/abs/2208.11416). For the cosmological fermion mode framework see [Greene and Kofman](https://arxiv.org/abs/hep-ph/0003018).

During $dn$ the new shell supplies $4N(m/2)^3\,dn/(2\pi^2)$ states per physical volume, including spin and antiparticles. Each carries energy $m/2$. Dividing by $3M^2m^2$ gives $b\,dn$ at full occupancy. Use

$$
 \frac{dE}{dn}=-3E-bP,\qquad
 \frac{dR}{dn}=-4R+bP,\qquad
 y^2=E+R+W/a^4.
$$

The source cancels in the sum. For $P=\tau$, the physical transfer per time is $Hb\tau=\Gamma_0 E$, recovering the dilute decay law. We compare three prescriptions.

| Model | $P$ | Interpretation |
|---|---|---|
| sweep | $1-e^{-\tau}$ | Coherent passage through one initially empty resonance |
| dephased | $(1-e^{-2\tau})/2$ | Rate comparison from $df/d\tau=1-2f$ with $f(0)=0$ |
| dilute | $\tau$ | Constant-width extrapolation, unphysical as a probability for $\tau>1$ |

The rate comparison treats production and inverse transitions with the same coefficient and equal spin occupations. No scattering calculation selects this comparison. The two bounded models represent distinct assumptions. Neither includes a daughter decay or replenishment of the band during the passage.

## 3. Two bounds from the available states

**Capacity.** At any time each of the $4N$ states at a momentum can be occupied at most once. If no daughters are emitted above $m/2$ and none are removed or scattered, then

$$
 R\le\frac{4N}{2\pi^2(3M^2m^2)}\int_0^{m/2}p^3\,dp=\frac b4.
$$

Define $\beta=g^2/b\simeq1.47739$, $\Omega=E/y^2$ and $d_i=W/y_i^2$. Since $d\ln(a^4y^2)/dn=\Omega$, the hidden fraction never exceeds $d_i$. At equality of the scalar and total radiation, $R\ge y^2(1/2-d_i)$. Therefore

$$
 \boxed{\frac{H_{\rm eq}}{\Gamma_0}\le[2\beta(1-2d_i)]^{-1/2}.}
$$

**Total energy eventually deposited.** For $0\le P\le1$, $d(a^3 E)/dn\ge-b a^3$ gives

$$
 E\ge\max\{0,(E_i+b/3)a^{-3}-b/3\}.
$$

This is saturated by filling every new shell until the field is depleted at $a=(1+3E_i/b)^{1/3}$. Integrating $d(a^4y^2)/dn=a^4 E$ using the lower bound gives, for complete eventual transfer with $a^4E\to0$,

$$
 \boxed{\lim_{a\to\infty}a^4R\ \ge\ \frac b4
 \left[\left(1+\frac{3E_i}{b}\right)^{4/3}-1\right].}
$$

The earliest permitted transfer leaves the least comoving radiation. Waiting lets the slower-redshifting field contribute more. The argument needs no specific sweep probability beyond the assumed bound. It depends on dust averaging, the shell support and no other sinks. Broader momentum support, additional harmonics, daughter scattering, thermal masses or new sources can alter these conclusions.

## 4. What this would imply for the visible sector

The rate relative to the vacuum value is $P/\tau$. At $H=\Gamma_0$, $\tau=\beta\Omega$ is 1.2671–1.2673 for the sweep, even though the envelope mass is smaller than $0.0007m$. The following ranges cover the 40 histories at all three onsets. $\Delta_{\rm proj}$ assumes eventual conversion of the entire daughter gas to thermal visible radiation.

| Model | $P/\tau$ at $H=\Gamma_0$ | $4R/b$ then | $H_{\rm eq}/\Gamma_0$ | $10^5\Delta_{\rm proj}$ |
|---|---:|---:|---:|---:|
| sweep | 0.5669 | 0.8402–0.8406 | 0.38851–0.38854 | 7.69–8.54 |
| dephased | 0.3443 | 0.4860–0.4862 | 0.32043–0.32045 | 6.69–7.43 |
| dilute | 1 | 1.9384–1.9504 | 0.5780–0.5800 | 11.11–12.73 |

The capacity bound gives $H_{\rm eq}/\Gamma_0<0.58237$ in all the control backgrounds. Even though the dilute equality time superficially satisfies this test, its gas overfills the available states earlier. Carrying that much massless energy with unit occupation would need support out to about $1.18(m/2)$ or higher. This discrepancy concerns the model of free fermion daughters. A [prescribed rate into a thermal bath](../HDBLAST_DISCHARGE_20261215/delayed.md) has different assumptions.

With $Y=\lim a^4R$ and the [previous entropy convention](../HDBLAST_CROSSING_20261215/kinetic.md), set $B_\nu=(4/7)(10.75)(10.75/106.75)^{1/3}$ and $\Delta_{\rm proj}=B_\nu W/Y$. The integrated bound above implies $\Delta_{\rm proj}<1.133\times10^{-4}$ in these histories with a bounded shell source and complete depletion. This is a projection. No thermalization interaction has been derived. If only fraction $v$ of $Y$ becomes visible at a later time, with the rest staying decoupled and relativistic,

$$
 \Delta_{\rm final}=\frac{\Delta_{\rm proj}+B_\nu(1-v)}{v},
 \qquad
 v\ge\frac{B_\nu+\Delta_{\rm proj}}{B_\nu+0.10}
$$

is required to reach the illustrative 0.10 target. The sweep needs about **96.62%** conversion. This estimate assumes the visible degrees of freedom are 106.75 at thermalization, no later sources and no other visible bath. An interaction that transfers energy during the resonance epoch could change the mode dynamics and invalidate the gas capacity test.

## 5. Independent local spinor check

[late_probe.py](late_probe.py) solves the time-dependent two-level equation directly at a representative $\tau=1.2672$ and $y=g$. Use $s=m(t-t_{\rm res})$, $q=p/m=e^{-ys}/2$ and $z=h\Phi_{\rm amp}/m=\sqrt{2y\tau/\pi}\exp[-(3+P_{\rm sweep}/\tau)ys/2]$. This local background holds the expansion and transfer rates fixed near resonance. It includes the changing momentum and envelope.

$$
 i\frac{d\psi}{ds}=[q\sigma_z+z\cos(s+\varphi)\sigma_x]\psi .
$$

The solver keeps the oscillating term, samples $\varphi=0,\pi/3$ and propagates on $|s|\sqrt{y/2}\le T$ for $T=8,16$. A fourth-order Magnus method uses two Gauss nodes per step. For generator $A=-i\mathcal H$ at the earlier and later nodes, its exponent is $\delta(A_1+A_2)/2-\sqrt3\,\delta^2[A_1,A_2]/12$ with step $\delta$. The largest probability change from $2^{19}$ to $2^{20}$ steps is below $3.1\times10^{-7}$.

Endpoint states matter. We compare the massless basis (lower component in, upper component out) with the instantaneous lower branch of the rotating Hamiltonian at both ends. Write $u=s+\varphi$, $D=\exp(-iu\sigma_z/2)$ and $\theta=\operatorname{atan2}(z/2,q-1/2)$. Use $D v_-$ for the rotating state, where $v_-=(-\sin(\theta/2),\cos(\theta/2))^{\mathsf T}$. We also test $D C v_-$ using

$$
 C=\frac{1}{\sqrt{1+|c|^2}}
 \begin{pmatrix}1&c\\-c^*&1\end{pmatrix},
 \qquad c=-\frac z4 e^{2iu}.
$$

The off-diagonal part of $i\,dC/ds$ cancels the fast term in the transformed equation to leading order when $z$ changes slowly. Only the endpoint states use this correction.

| $T$ | Massless basis | Rotating basis | Rotating with fast correction |
|---:|---:|---:|---:|
| 8 | 0.78484–0.78502 | 0.71810–0.71829 | 0.7183150–0.7183157 |
| 16 | 0.71270–0.71314 | 0.71823–0.71866 | 0.7183744–0.7183749 |

The corrected $T=16$ probabilities differ by less than $7\times10^{-6}$ from $1-e^{-1.2672}=0.71838095$ in this probe. The large endpoint variation in the massless basis warns against generalizing that numerical agreement to the physical spectrum. The test samples a single local passage, assumes an incoming state and does not evolve the complete many-body system.

## 6. Replay and truncation

Run `python3 -I -B late.py` with NumPy and SciPy. Add `--write` to regenerate [late.csv](late.csv). The script checks the same free evolution through the 65th zero in phase and time variables. It then solves the late equations with DOP853 using $\ell=\ln(H_i/H)$ and $q=H/\Gamma_0$ with $q_i=$ **start**. Here $q$ denotes a Hubble ratio, distinct from the local spinor momentum above. Write $\alpha=(P/\tau)/q$, so

$$
 \tau=\beta q\Omega,\qquad
 \frac{dn}{d\ell}=\frac{2}{4-\Omega},\qquad
 \frac{d\ln\Omega}{dn}=1-\Omega-\alpha .
$$

An RK45 check evolves $\ln(a^3E/y_i^2)$ and $a^4R/y_i^2$ in $n$ instead. At $q=1,0.01$ the relative Hubble and absolute log-fraction differences were below $8\times10^{-11}$. These are numerical comparisons within the averaged model.

The depth $\tau$ decreases because $d\ln\tau/dn=-1-\Omega/2-\alpha$. Thus $\alpha$ increases and eventually exceeds one. At the numerical cut $q=0.01$, $\alpha>99$. Thereafter $\Omega\le\Omega_{\rm cut}\exp[-(\alpha_{\rm cut}-1)(n-n_{\rm cut})]$. This proves depletion and bounds the remaining change of $\ln(a^4y^2)$ by $\Omega_{\rm cut}/(\alpha_{\rm cut}-1)<2.5\times10^{-23}$. This tail bound is far below floating-point error. It gives no physical error estimate for the averaged equations.

The columns **n65** and **n_start** are $\ln x$ from the first zero. **dust65**, **hidden_start** and **mass_start** are $J_{65}$, $d_i$ and the initial envelope mass divided by $m$. **delta_limit** and **equality_limit** apply to bounded shell production only. The **one** columns and **rate_ratio** refer to $H=\Gamma_0$. **equality_H** is $H_{\rm eq}/\Gamma_0$. At the cut **n_cut** counts from the switch, **scalar_cut** is $\Omega$, **total_cut** is $a^4y^2/y_i^2$ and **log_tail_max** is the remaining logarithmic bound. **delta_projection** uses the total comoving energy at the cut after subtracting $W$.

# How much can repeated bursts transfer, even if their phases cooperate?

[Study guide](README.md) · [Bounds](proof.csv) · [Replay](proof.py) · [Earlier single passage](../HDBLAST_CROSSING_20261215/cap.md)

**The share of nonhidden energy in gas and visible light stays below 0.0662% throughout the first 64 passages through the field minimum** under the upper-half force test below. This holds at every time from the first zero until immediately before zero 65, allowing constructive interference, reversible mass changes, arbitrary decay times and unequal couplings. The proof also covers longer sequences under the same assumptions.

At zero 65, converting all the remaining field and gas to light would give fewer than 0.06745 extra neutrino units. The actual bursts have supplied so little light that the same hidden energy divided by the light already present gives a ratio above 42.53 in those units. The latter is an energy comparison during scalar domination. Neither number is a prediction for the cosmic microwave background. The expansion has opened a window for efficient late reheating. This channel alone has yet to provide it.

## Model and results

Use the 40 [first zeros](../HDBLAST_CROSSING_20261215/crossings.csv) with prior drag 0.30 and the [kinetic normalization](../HDBLAST_CROSSING_20261215/kinetic.md). Normalize the scale factor $a=1$ at the first zero. Use a homogeneous quadratic field with the force from a nonthermal Dirac gas, isolated conformal hidden radiation and freely redshifting visible decay products. There is no initial gas or visible light. The bare fermion masses vanish and the couplings $h_i$ denote nonnegative magnitudes. We assume a regular solution between isolated, energy-conserving crossings with no reversal at a zero.

At a crossing, the fermion occupations may change with any phases consistent with the two-state map below. Between crossings, momenta redshift freely and particles can decay into visible radiation. There is no intervening production, inverse reaction, scattering or energy returned by visible light. The gas contributes the usual kinetic density, pressure and restoring force. Coherence can affect occupations at crossings, but no anomalous quantum stress is included between them.

For at most $N=160$ Dirac species the [previous force fit](../HDBLAST_CROSSING_20261215/cap.md) gives an upper bound $B_4$ on $\sum_i h_i^4$. We separately test a 1% tolerance on the upper half of the exit amplitude and over its full range. These fits allow a mass and quartic counterterm and assume no additional cancellation of the static one-loop logarithm. The trajectories retain an exactly quadratic potential. The force fit is a separate condition on couplings. It does not bound the error of the dynamics with a modified potential. A static formula near a mass zero has additional limitations.

The weak example has 160 equal couplings with $g=\sum h_i^2/(8\pi)=5.1\times10^{-7}$, using $B_4=(8\pi g)^2/160$. It passes both static tests. Each column below gives an upper bound in parts per million of nonhidden energy, rounded upward over all 40 input histories.

| Coupling test | Through 64 passages | Through 200 passages |
|---|---:|---:|
| Upper-half fit | 662 | 1,266 |
| Full-range fit | 335 | 648 |
| Weak example | 320 | 620 |

These bounds apply to a sequence of assumed production events. With the weak coupling, the formation momentum divided by the field mass is already below 2.21 at zero 65 and below 1.25 at zero 201. The approximation by isolated Gaussian events becomes questionable as this separation of scales vanishes. Later counts stress the mathematical model. A finite set of probes cannot establish its high-momentum behavior.

## 1. Bound each occupation increase

At zero $j$, write $u_j=|U_j^-|$ for the incoming field speed. For species $i$ define

$$
 C=\sqrt{6}M/m_\phi,\qquad
 K_{ji}^2=C h_i u_j,\qquad
 \kappa=\frac{p_{\rm physical}(t_j)}{m_\phi K_{ji}},\qquad
 P_{\rm tr}=e^{-\pi\kappa^2}.
$$

Skip zero couplings. As in the [second-passage calculation](../HDBLAST_CROSSING_20261215/return.md), a mode has a positive two-state density matrix of trace one. If $\Pi$ projects onto the populated level and $W$ is the crossing unitary, the change of occupation is the expectation of $W^\dagger\Pi W-\Pi$. Its trace is zero and the trace of its square is $2P_{\rm tr}$, so its eigenvalues are $\pm\sqrt{P_{\rm tr}}$. This bounds the change for every phase. The first passage starts empty and gives exactly $P_{\rm tr}$. Thus

$$
 D_{ji}(\kappa)=\max(0,n^+-n^-)\le e^{-\pi\kappa^2/d_j},\qquad
 d_1=1,\quad d_{j>1}=2 .
$$

For an upper bound count every positive increase as a new population. Any negative change can be treated as removal of a portion of an earlier population. This bookkeeping works mode by mode because none of the populations can become negative. Each portion can contribute at most once, either as a survivor, or through its decay to radiation. A portion removed at a crossing no longer contributes. This argument needs no assumption of randomized phases.

## 2. Bound the dilution of the nonhidden energy from both sides

Write $y=H/m_\phi$, $S=\Phi/(\sqrt6 M)$, $S'=U$ and $U'=-S-3yU-F$, with primes in units of field mass time. Let

$$
 r=S^2+U^2+\rho_\psi+\rho_v,\qquad y^2=r+w/a^4,\qquad
 \eta=\frac{\rho_\psi+\rho_v}{r}.
$$

Here $w$ is the hidden density at the first zero, $\rho_\psi$ the live particle gas and $\rho_v$ the visible light. The kinetic trace gives $2SF=\rho_\psi-3p_\psi\ge0$ with $p_\psi\ge0$. Use the [virial identity](../HDBLAST_CROSSING_20261215/bound.md) with $P=-SU$, $c=3y/2$, $L=a^3(r-3yP)$. Then

$$
 L'=-3y'a^3P-ya^3(3p_\psi+3SF+\rho_v),\qquad y'\le0 .
$$

At a zero, $P=0$ and $L$ is continuous. Here $c\le c_1<1$ where $c_1=3y_1/2$ and $y_1$ is the Hubble ratio at the first zero. Temporarily suppose $\eta\le\epsilon=0.002$. We will prove this condition by a first-exit argument. The trace implies $0\le3p_\psi+3SF+\rho_v\le 3\epsilon r/2$. Since $2|P|\le r$,

$$
 -\frac{L}{2(1+c)}\le a^3P\le\frac{L}{2(1-c)},\qquad
 \frac{c'}{1+c}-\alpha y\le\frac{L'}{L}\le\frac{-c'}{1-c},
 \qquad \alpha=\frac{3\epsilon}{2(1-c_1)} .
$$

Set $\nu=1-\alpha>0$. Starting at any zero $j$ with $r_j=r(t_j)$ and $x=a/a_j$, integration yields

$$
 \boxed{\frac{r_j x^{-\alpha}}{1+c_j}\le x^3r\le\frac{r_j}{1-c_j}.}
$$

The estimate applies at every subsequent time where the temporary assumption holds. It provides an upper bound for the future field amplitude and a lower bound for the denominator of the energy share. In particular, $x^4r\ge r_j x^\nu/(1+c_j)$. From $r_1=u_1^2$ the hidden fraction of the total energy is at most

$$
 z_{\max}=\frac{(1+c_1)w}{u_1^2+(1+c_1)w}.
$$

## 3. Limit the speed at later crossings

Unwrap $\theta=\operatorname{atan2}(S,U)$ in the direction of travel. The field energy is positive under the temporary assumption. Across a crossing $\theta$ is continuous. On the arc beginning at zero $j$,

$$
 \theta'=1+c\sin 2\theta+\frac{SF}{S^2+U^2},\qquad
 1-c_j\le\theta'\le1+c_j+b,\qquad b=\frac{\epsilon}{2(1-\epsilon)}.
$$

The width of each arc in angle is $\pi$. The Friedmann equation gives

$$
 (1/y)'=\frac{3U^2+3(\rho_\psi+p_\psi)/2+2(\rho_v+w/a^4)}{y^2}
 \ge(3-3\epsilon/2-z_{\max})\cos^2\theta .
$$

To see the inequality, multiply the nonscalar contributions by $\cos^2\theta\le1$ and use that the gas plus light fraction of the total is at most $\epsilon$. Averaging $\cos^2\theta$ over a half rotation in **angle** gives $1/2$. Define $G=(3-3\epsilon/2-z_{\max})/2$. Starting with $t^-_0=t^+_0=0$, compute

$$
 Y_j=(1/y_1+G t^-_{j-1})^{-1},\quad \bar c_j=3Y_j/2,\qquad
 t^-_j=t^-_{j-1}+\frac{\pi}{1+\bar c_j+b},\qquad
 t^+_j=t^+_{j-1}+\frac{\pi}{1-\bar c_j}.
$$

Inductively $y_j\le Y_j$ and $t^-_j,t^+_j$ bracket the elapsed time to zero $j+1$. This uses a uniform angular speed bound on each arc, allowing $y$ to vary within the arc. A speed ceiling is $v_1=u_1$ and $v_{j>1}=Y_j$ since $u_j\le y_j$.

## 4. Count work on each new population

At any time after creation, a particle carries comoving energy $aE$. If it decays, the radiation preserves that comoving energy. The upper virial bound gives $x^2 S^2\le r_j/(1-c_j)$ for $x\ge1$. Thus the comoving energy per particle divided by $a_j m_\phi K_{ji}$, at survival or earlier decay, is at most

$$
 \sqrt{\kappa^2+\frac{K_{ji}^2 r_j}{(1-c_j)u_j^2}} .
$$

Including four spin and antiparticle states, the [kinetic normalization](../HDBLAST_CROSSING_20261215/kinetic.md) contributes a prefactor $4 h_i^2u_j^2/(\pi^2 x^4r)$ to the occupation integral for the energy share. Use $x^4 r\ge r_j/(1+c_j)$ and $u_j^2\le r_j$ to bound the share credited to event $j$ by

$$
 \frac{1+\bar c_j}{\pi^3}\sum_i h_i^2
 \int_0^\infty 4\pi \kappa^2 D_{ji}(\kappa)
 \sqrt{\kappa^2+\frac{C h_i v_j}{1-\bar c_j}}\,d\kappa .
$$

For $D=e^{-\pi\kappa^2/d_j}$ the measure $4\pi\kappa^2D\,d\kappa$ has mass $d_j^{3/2}$ and normalized second moment $3d_j/(2\pi)$. Write $H_k=\sum_i h_i^k$. Cauchy–Schwarz bounds the square of the summed integral by

$$
 d_j^3\left(\frac{3d_j}{2\pi}H_2^2+\frac{Cv_j}{1-\bar c_j}H_2 H_3\right).
$$

Using $H_2\le\sqrt{NB_4}$ and $H_3\le N^{1/4} B_4^{3/4}$ gives the final ceiling after $n$ passages

$$
 \boxed{\eta\le R_n=\frac{\sqrt{NB_4}}{\pi^3}
 \sum_{j=1}^n d_j^{3/2}(1+\bar c_j)
 \sqrt{\frac{3d_j}{2\pi}+\frac{Cv_j(B_4/N)^{1/4}}{1-\bar c_j}} .}
$$

The bound sums all earlier populations and allows each to keep credit for its maximum energy. It applies to every time before the next zero. In each of the tabulated histories $R_{200}<0.002$. If $\eta$ first reached 0.002 during an arc, the argument up to that point would give a strictly smaller value. At an impulse the estimate requires only the incoming state, continuity of $r$ and the allowed occupation change. A jump across 0.002 is therefore impossible as well. This closes the temporary assumption up to the stated passage count.

### If the crossings have a different spectrum

Only two moments of $D_{ji}$ are needed. Suppose for every event and species

$$
 4\pi\int_0^\infty\kappa^2D_{ji}\,d\kappa\le\gamma_2 d_j^{3/2},
 \qquad
 4\pi\int_0^\infty\kappa^4D_{ji}\,d\kappa
 \le\gamma_4 d_j^{3/2}\frac{3d_j}{2\pi}.
$$

In Cauchy–Schwarz the momentum term then scales by at most $\gamma_2\gamma_4$ and the mass term by $\gamma_2^2$. Multiply $R_n$ by $\max(\gamma_2,\sqrt{\gamma_2\gamma_4})$. If the result remains below 0.002 the same proof works. Across 64 passages even tripling both moments in the upper-half test leaves the share below 1,986 parts per million. For the weak example a factor six leaves it below 1,920 parts per million. The integrals include the full momentum tail. Tests over a finite range or selected backgrounds cannot establish a uniform bound on them.

## 5. Separate the available expansion from the light actually produced

At zero $n+1$ put $p=(3+\alpha)/2$. Integrate $a'=ay$ using the two virial bounds from the first zero, dropping hidden energy only for the lower estimate. This yields

$$
 a_-=\left(1+\frac{p u_1 t_n^-}{\sqrt{1+c_1}}\right)^{1/p}
 \le a\le
 \left(1+\frac32\sqrt{\frac{u_1^2}{1-c_1}+w}\ t_n^+\right)^{2/3}=a_+.
$$

For $\Delta_1=B_\nu w/u_1^2$ use the ideal entropy factor from the earlier study. The hypothetical conversion of all nonhidden energy at this zero would give

$$
 \frac{\Delta_1(1-c_1)}{a_+}\le \Delta_{\rm flash}=\frac{B_\nu w}{a^4r}
 \le\frac{\Delta_1(1+c_1)}{a_-^\nu}.
$$

The upper bound is below 0.10 by zero 37 in all 40 histories. At zero 65 the interval across histories is $0.02722<\Delta_{\rm flash}<0.06745$. The comparison using just the visible light $V=a^4\rho_v$ obeys $B_\nu w/V\ge\Delta_{\rm flash}/R_n$ for the Gaussian model, interpreted as infinity if $V=0$. The per-history lower bounds at zero 65 exceed 42.53 for the upper-half test and 85.26 for the weak case. The field still holds most of the energy. A subsequent decay would change the ratio.

## Replay and interpretation

Run `python3 -I -B proof.py` to compare [proof.csv](proof.csv) or append `--write` to regenerate it. Inputs are [the crossing states](../HDBLAST_CROSSING_20261215/crossings.csv) and [the moment budgets](../HDBLAST_CROSSING_20261215/cap.csv). The 1,200 rows are 40 initial histories, three coupling tests and ten passage counts. **share_max** uses all gas and visible radiation. The scale bounds, **flash_min**, **flash_max** and **light_ratio_min** refer to the next zero just before its impulse. **K_equal_next_max** bounds the formation scale ratio for equal couplings at the specified budget and 160 species. It is not a per-species maximum for arbitrary unequal couplings. The estimates are analytic under the model assumptions. The numerical values inherit the accuracy of the initial states and static force fits.

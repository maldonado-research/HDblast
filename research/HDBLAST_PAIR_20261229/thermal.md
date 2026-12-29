# Can the released field be thermal?

[Work and distances](thermal.csv) · [Verification](thermal.py) · [Schmidt probabilities](schmidt.csv) · [Pulse endpoints](results.csv) · [State evolution](state.py)

**The field retains a measurable memory of pair production.** In the two-multiplet run `B10b1_wide`, the free Gibbs state with the same field energy would give an odd count in the lowest oscillator 38.17% of the time. The model gives zero. Even allowing arbitrary field-only unitary operations and fitting the temperature freely leaves at least 10.11% trace distance from the free Gibbs family for the recorded spectrum.

These are tests of a hypothetical measurement after a sudden release. The simulated pulse itself ends with the coupling still present. Neither the existence of free particles at that instant nor a thermal plasma follows from a nonzero energy share.

## Define the detector and charge for the switch

At $R=4$ switch $g$ to zero instantaneously, leaving the joint state unchanged. Use the [pulse Hamiltonian](limits.md) in conformal units. Write $K$ for the expectation of the bare pump energy $(P^2+Y^2-1)/2$ and $H$ for the joint excitation above the interacting ground $G$. The detector now counts free quanta at frequencies $n$ in the $n^2$ real oscillators of each retained multiplet. Define

$$
 E_f=\sum_{n=1}^M n\sum_{i=1}^{n^2}\langle N_{ni}\rangle,\qquad
 Q=K+E_f-H.
$$

The `free` column gives $E_f$. The `switch` column charges the **whole** energy change $Q$ for a Hamiltonian whose ground energy is calibrated to zero at each endpoint. This includes switching off the frequency-dependent subtraction in $h(Y)$ and undoing the subtraction of $G$. With the unshifted $H_0$ the switch costs $Q-G$ (`bare_switch`). Equivalently $Q$ measures cost relative to an ideal adiabatic ground-to-ground change whose unshifted work is $-G$. The external device and its offset convention matter. The pulse solver does not implement this operation or its gravitational feedback.

Apply exactly the same test to the undriven correlated ground state. It can have large $E_f$ despite $H=0$. Each `delta_` column subtracts this control from the corresponding test. The difference in switch costs is independent of the choice of offset. The control isolates how the drive changes this particular experiment.

## What a single oscillator can reveal

The Hamiltonian is invariant under independent orthogonal rotations within each real multiplet. Its ground state is a singlet, and driving the pump alone preserves that subspace, even with a self-consistent classical trajectory. In creation-operator polynomials the sole invariant generator for one vector of dimension $d=n^2$ is its squared length. Thus the singlet at $2k$ quanta is unique and proportional to

$$
 \left(\sum_{i=1}^{d} a_i^{\dagger 2}\right)^k |0_f\rangle.
$$

Each real mode has even parity, including after tracing out the pump. This also holds after any real orthogonal basis change within a level. A single odd count in an ideal measurement would falsify this closed launch mechanism under its stated initial conditions. Loss, extra interactions, or a different detector basis could change the test.

For a joint number measurement conditional on $k$ pairs in the multiplet, one oscillator has

$$
 \Pr(N_i=2j\mid k)=\binom{k}{j}
 \frac{(1/2)_j ((d-1)/2)_{k-j}}{(d/2)_k},
 \qquad \mathbb E[N_i\mid k]=2k/d,
$$

where the parentheses with subscripts denote rising factorials. Expanding the pair polynomial gives squared weights proportional to the product of $(1/2)_{j_i}/j_i!$. Summing over the other $d-1$ modes by the binomial series gives the formula. At $d=1$, $j=k$ with certainty. These statements do not assume independent squeezed states or a classical pump.

## How much work can the field return?

The joint state is pure. The nonzero reduced eigenvalues of field and pump are the same sorted Schmidt probabilities $\lambda_i$, starting at $i=0$. Their entropy $-\sum_i\lambda_i\ln\lambda_i$ measures entanglement in nats. Let $e_i$ and $s_i$ be increasing free energies with multiplicities in the full and singlet subspaces. Their generating series are

$$
 \sum_i t^{e_i}=\prod_{n=1}^M(1-t^n)^{-n^2},\qquad
 \sum_i t^{s_i}=\prod_{n=1}^M(1-t^{2n})^{-1}.
$$

A cyclic external drive acting only on the released field preserves its spectrum. The lowest mean energy under arbitrary such unitary control is $P_f=\sum_i\lambda_i e_i$. The symmetry-preserving minimum is $P_s=\sum_i\lambda_i s_i$. To see this, the probability in any set of $j$ orthogonal states is at most the sum of the $j$ largest eigenvalues. Place the eigenvectors in descending weight on ascending energies to saturate all cumulative low-energy bounds simultaneously. A unitary in the singlet block extends by the identity on its complement. These optima use the full free ladders at fixed $M$, with finite-rank numerical states embedded in them.

The maximum mean work (ergotropy) is $W=E_f-P_f$ or $W_s=E_f-P_s$. In fact $P_f\le P_s/2\le E_f/2$. Map every singlet with $k_n$ pairs per level to a distinct full-space number state with $k_n$ quanta in the first oscillator of that level. Its energy is halved, so $e_i\le s_i/2$. Thus even a mixed singlet with nonzero free energy admits substantial ideal work recovery if symmetry can be broken. The two **net** returns after paying for release are

$$
 W-Q=H-K-P_f,\qquad W_s-Q=H-K-P_s.
$$

Neither protocol can use pump energy, ancillas, dissipation or measurement feedback. Arbitrary unitary control is an ideal upper limit. No cost of preparing the original pulse has been deducted from these returns.

| B, offset 1 | $E_f$ | $Q$ | $W$ | Net | Symmetric net | Change in net vs ground |
|---|---:|---:|---:|---:|---:|---:|
| $g=0$, base | 0 | 0 | 0 | 0 | 0 | 0 |
| $g=1$, base | 0.01268 | 0.00324 | 0.01064 | 0.00740 | 0.00537 | 0.01152 |
| $g=3$, base | 0.22709 | 0.15236 | 0.20115 | 0.04879 | 0.02284 | 0.08311 |
| $g=6$, base | 0.86358 | 0.78187 | 0.79963 | 0.01776 | −0.04619 | 0.09104 |
| $g=10$, base | 1.62212 | 1.58700 | 1.54445 | −0.04255 | −0.12023 | 0.06698 |
| $g=6$, larger | 3.06785 | 2.76039 | 2.85523 | 0.09484 | −0.11793 | 0.35998 |
| $g=10$, wide | 6.53991 | 6.31182 | 6.27176 | −0.04006 | −0.30848 | 0.41999 |

At $g=10$ on the wide grid the ground control alone gives $E_f=4.75745$ and net $-0.46004$. The pulse raises the net by $0.41999$ but still fails to pay for the calibrated switch. Using the unshifted Hamiltonian adds $G=0.49893$ to both returns, making the final `bare_net` positive at $0.45888$. With the offset removed (`B10b0_wide`), the pulse actually **reduces** $E_f$ by $1.83698$ while increasing the net by $0.14193$. A raw count difference can even have the wrong sign as a guide to useful work.

## A temperature fit cannot erase the spectrum

Take a free Gibbs product with $z=\exp(-\beta)$ in $[0,1)$. Its vacuum, all-even and singlet probabilities are

$$
 C(z)=\prod_n(1-z^n)^{n^2},\qquad
 A(z)=\prod_n(1+z^n)^{-n^2},\qquad
 B(z)=C(z)\prod_n(1-z^{2n})^{-1}.
$$

The first mode alone has odd probability $z/(1+z)$. For joint counts, the model has zero weight outside the all-even outcomes and vacuum weight at most $\lambda_0$. Adding the thermal excesses for these disjoint events gives the total variation lower bound

$$
 D_{\rm count}(z)\ge 1-A(z)+\max(0,C(z)-\lambda_0).
$$

For $M=1$ the minimum of this lower bound is $(1-\lambda_0)/(2-\lambda_0)$ at $z=1-\lambda_0$. The singlet projector gives a trace-distance floor $1-B(z)$.

A sharper test uses **every** Schmidt probability. The smallest trace distance $\tfrac12\|\rho-\tau_z\|_1$ after arbitrary symmetry-preserving field unitaries is

$$
 D_s(z)=1-\sum_i\min(\lambda_i,C(z)z^{s_i}).
$$

The trace norm of a Hermitian difference dominates the sum of absolute differences of decreasing eigenvalues (the Lidskii–Mirsky inequality). Apply this in the singlet block and add the fixed thermal trace outside. Aligning eigenvectors as for passive energy attains the bound. The argument extends from finite matrices by trace-norm approximation. Replacing $s_i$ by $e_i$ gives $D_f(z)$ even for arbitrary symmetry-breaking field unitaries. These comparisons allow unlimited work. They do not allow extra degrees of freedom to carry away entropy.

| Run | Joint count floor | Symmetric trace floor | Unrestricted trace floor |
|---|---:|---:|---:|
| B10b1_base | 6.9273% | 6.9273% | 0.2428% |
| B10b1_two | 22.0248% | 22.1767% | 10.0307% |
| B10b1_larger | 22.1682% | 22.3231% | 10.1113% |
| B10b1_wide | 22.1786% | 22.3338% | 10.1162% |
| B10b0_wide | 6.4396% | 6.4423% | 1.2398% |
| B10b1_wide, ground | 10.8336% | 10.8494% | 3.0427% |

Each column allows its own best temperature. Counts refer to the direct measurement or symmetry-preserving operations. The unrestricted floor concerns trace distance, which can require a more general measurement. For a separate energy-matched test, `matched_z` solves $E_f=\sum_n n^3 z^n/(1-z^n)$. The other `matched_` columns give first-mode odd probability, joint count bound, weight outside the singlet, and $D_s$ respectively. For `B10b1_wide` the energy fit alone gives a joint count floor of about 83.01%.

## Reproduce and interpret the precision

Run `python3 -IB thermal.py` in this directory to check both stages of each run. Add `--write` to regenerate the table. The script checks purity, energy identities, the uncoupled control, level degeneracies, and the exact rational one-mode marginal through 25 pairs for $d=4$. It also checks the pump entropy ceiling $(1+m)\ln(1+m)-m\ln m$ with $m=\sqrt{\operatorname{Var}(Y)\operatorname{Var}(P)}-1/2$. Centering and squeezing the pump equalizes its variances at this mean occupation, and the Gibbs state maximizes entropy at fixed mean energy.

The three `_ppm` columns are rounded-down lower bounds in millionths for the **normalized decimal spectra stored in the CSV**. The verifier maximizes the corresponding overlap over dyadic intervals $[l,r]$. It bounds each spectral term above by $\min(\lambda_i,C(l)r^{e_i})$ or its singlet version. The count overlap is at most $A(l)-\max(0,C(r)-\lambda_0)$. Left endpoint evaluations bound the maximum from below. Integer arithmetic rounds outwards at scale $10^{18}$. The largest remaining upper bound is split until the gap is at most $10^{-7}$, giving at most 1.1 millionths slack including rounding. For a two-weight spectrum $(1-v,v)$ at $M=1$, the verifier checks the analytic minimum $1-(1-v)(1+v^2)$ of $D_s$ at $z=v$.

These arithmetic bounds cover only the temperature minimization. They do not bound solver and cutoff errors. The base run has one multiplet. The other grids shown have two, with different numerical resolutions. The large change when adding the second multiplet precludes a continuum inference. Tests concern the whole retained field after the specified switch. Local equilibration, an interacting Gibbs comparison, scattering into new channels and an actual mechanism for release remain open.

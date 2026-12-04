# Can a fast HDblast source charge an initially empty slow oscillator?

The late-release study assigned 0.0006 energy per emitter copy to a slow oscillator at launch. That amount worked for some phases. Here the slow oscillator starts with zero displacement, zero momentum and zero energy. We ask whether a conservative device could transfer the same amount from the fast source. We freeze the geometry, put the oscillators at the same position with a common clock, and close their radiation ports during preparation. All energies are local model energies per emitter copy and unit solid angle. [Versioned archive](https://doi.org/10.5281/zenodo.24844189) · [Late-release study](../HDBLAST_DYNAMIC_RESERVOIR_20261204/) · [Original donor energies](../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Original frequency and amplitude convention](../HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/native/check.py)

## A bound for linear springs

Suppose all masses have been absorbed into the coordinates, the restoring matrix $K$ is constant, symmetric and positive definite, and the Hamiltonian is

$$
H=\tfrac12(p^T p+q^T Kq).
$$

The equations $\dot q=p$ and $\dot p=-Kq$ conserve a second quadratic quantity,

$$
J=\tfrac12(p^T K^{-1}p+q^T q).
$$

Its derivative vanishes because $p^T K^{-1}\dot p=-p^T q$. For the receiver coordinate $s$, Cauchy–Schwarz gives $p_s^2\le K_{ss}p^T K^{-1}p$ and $q_s^2\le q^T q$. Its bare energy therefore satisfies

$$
U_s=\tfrac12(p_s^2+K_{ss}q_s^2)\le K_{ss}J.
$$

In the HDblast launch both fast donors start displaced and at rest. They have diagonal bare stiffnesses $\Omega_1^2$ and $\Omega_2^2$ with no direct spring between the two donors. The slow receiver is empty and has $K_{ss}=\omega_s^2$. Any signed, constant coordinate couplings to the receiver are allowed as long as $K$ stays positive definite. At every subsequent time,

$$
U_s\le \omega_s^2\left(\frac{U_1}{\Omega_1^2}+\frac{U_2}{\Omega_2^2}\right).
$$

For the tested $\omega_s=4$, $\Omega_1=1511.7043847$ and $\Omega_2=6046.8175389$, the upper limits are $6.847\times10^{-6}$ in the center preparation and $6.789\times10^{-6}$ in the positive-offset preparation. The 0.0006 reference is more than 87 times larger in both. The bound persists arbitrarily near loss of positive definiteness. For an initially resting donor vector $d$ with internal mixing, its effective squared frequency is $d^TK_{DD}d/\lVert d\rVert^2$. Donor momenta, changing stiffness, expansion, or repeated extraction require a different energy account. Abruptly removing a coupling generally does work equal to the change in interaction energy. [Full bound, coupling dependence and clock conventions](linear-note.md)

## A smooth nonlinear coupling that can reach the reference

Let $X,Y$ be the first fast donor and the slow receiver, with unit kinetic masses. The second fast oscillator is a decoupled spectator. Add to the two bare oscillator potentials

$$
V_{\rm int}=-g\,Y f_\epsilon(X), \qquad
f_\epsilon(X)=\sqrt{X^2+\epsilon^2}-\epsilon.
$$

The force $g f_\epsilon(X)$ pushes the receiver in the same direction on both halves of a donor oscillation. The donor feels the reciprocal force $gY f_\epsilon'(X)$. With $0\le f_\epsilon(X)\le |X|$ and $\eta=g/(\Omega_1\omega_s)$, the full potential is bounded below by $(1-|\eta|)(\Omega_1^2 X^2+\omega_s^2Y^2)/2$. We used a common smoothing length $\epsilon=0.05\sqrt{2U_0}/\Omega_1$, where $U_0=U_1+U_2\simeq0.97811515$.

For small donor displacements the coupling begins with $-gX^2Y/(2\epsilon)$. A cubic interaction of this form is familiar from nonlinear phononics. Först and colleagues observed a lower-frequency crystal vibration driven by an excited infrared vibration, and Subedi, Cavalleri and Georges analyzed the reciprocal coupling between vibrational modes. In HDblast, choosing this interaction for an emitter is a model assumption. The crystal experiments establish that oscillations can exert a force with the same sign over successive half cycles in a physical system. They provide no measured coupling for a cosmological source. [Först et al., experiment and oscillator Hamiltonian](https://arxiv.org/abs/1101.1878) · [Subedi et al., two-mode theory](https://arxiv.org/abs/1311.0544)

At the sixth donor zero crossing, the interaction energy and both interaction forces vanish. An ideal instantaneous disconnect at this point has zero switching work and preserves both momenta. A disconnect made at the fixed time $5\pi/\Omega_1$ instead would add about 0.00087 per copy at the higher coupling, more than the reference energy. With the same coupling and the same disconnect rule for both launch preparations, we obtain the following bare receiver energies.

| Coupling $\eta$ | Center | Positive offset |
| ---: | ---: | ---: |
| 0.90 | 0.00057742 | 0.00057181 |
| 0.96 | 0.00065701 | 0.00065063 |

At $\eta=0.96$ the sixth crossing occurs near model time 0.01143136 in both preparations. The slow oscillator has positive velocity and is still close to zero displacement. Its phase, defined by $\operatorname{atan2}(p_s,\omega_sY)$, is about $88.69^\circ$. A fourth-order symplectic integration independently reproduces the energy and time of the transfer. Replacing the even force law by the odd function $f(X)=X$ yields only about $6.3\times10^{-6}$ at the sixth donor zero. At this instant in the nonlinear run the fast donor also has substantial momentum. Substituting this state into a shell launch needs a new evolution of both emitters and the geometry. A physical mechanism would have to achieve a coupling of this strength, close and reopen the ports, and realize the disconnect. The calculation establishes that one conservative local model can prepare the energy. Whether its joint state yields a late radiation era is open.

## Opening the radiating source

Opening the high-frequency port as soon as the sixth donor zero is reached would create a jump in the incoming wave on the initially empty bulk region. Instead, after the interaction is disconnected, all three oscillators evolve freely with the ports still closed. We open the original port at the first instant when the **sum** of its two donor currents vanishes. This takes approximately 0.001039 more units of source proper time. The handoff retains the signed positions and momenta of both donors and of the slow oscillator. There is no phase fit to a known late success. The slow phases are then 1.54372 radians in both preparations. Its energy still comes out of the original launch budget.

The resulting emitted wave is continuous at launch. Its initial slope differs from that of the original launch by less than 0.031% in both cases. An initially empty surrounding field has zero initial time slope, so the wave inherits a kink at this boundary. For these donor amplitudes every zero of the combined current has a nonzero slope. Obtaining a differentiable start would require additional source or initial-field physics. The mathematical construction also assumes an identification between clocks and energies in the co-located, fixed-radius device and on the two nearby emitting surfaces. A dynamical model of the device, including its gravitational stress and the mechanism that opens its ports, remains open. [Boundary calculation](handoff.py) · [Proof of the current-zero condition](handoff-note.md)

### Following the generated phase into the shell

Both preparations reached radius 120 on both radial grids, with the density-controlled interaction closed all the way from radius 2. The five-dimensional stage evolved the original emitting source, returning waves and wall geometry. The slow oscillator followed as a protected spectator. From radius 120 we used the homogeneous late receiver, carrying the wall state, the release field, the source energy and the signed phase across the match. The late interval spans 12 additional units of shell proper time.

| Preparation and radial grid | Slow phase at radius 120 (radians) | First barrier radius | First radiation-majority radius | Longest continuous expansion with radiation in majority (e-folds) |
| --- | ---: | ---: | ---: | ---: |
| Center, fourfold | 0.49130 | 175.26 | 376.07 | 1.10309 |
| Center, eightfold | 0.49164 | 175.29 | 376.21 | 1.10305 |
| Positive offset, fourfold | 2.79574 | No crossing | No majority | 0 |
| Positive offset, eightfold | 2.79463 | No crossing | No majority | 0 |

In the center run the shell grew by a factor of about **3.01** during one uninterrupted interval in which radiation supplied over half its modeled energy. The first majority crossing and the start of that uninterrupted interval are distinct events. Removing either the source port or the receiving interaction prevented crossing. Changing only the original preparation led to a different slow phase at the match and to no release by the end of the run, even though the slow oscillator held a similar amount of energy. The matched states also have different wall histories. The comparison establishes sensitivity to the joint preparation. Isolating phase alone requires holding the other fields fixed. [Native launch and receiver outcomes](joint-results.json) · [Independent late evolution](late-check-results.json)

The independent calculation used the amount of expansion as its time variable. On the finer center run it located the first full e-fold of continuous majority at radius 1025.95. From radius 120 to the first majority crossing, the total electromagnetic energy entering the shell on both faces was **0.000527%** of the radiation energy present at that crossing. The signed net electromagnetic transfer over the same interval was outward. Both energies include the appropriate expanding shell volume. The pulse triggered the release of stored field energy. [Independent energy budgets](late-check-note.md)

![Energy transferred to the initially empty oscillator during preparation, and the resulting radiation fractions on the expanding shell.](oscillator-handoff.png)

### Why the offset preparation stays below the barrier

The offset preparation released almost no radiation by 12 units of proper time after matching. At that point there is a stronger test than running it longer. Once the density switch has fully opened, add the releasable scalar energy, radiation energy, electromagnetic sheet energy and remaining emitter energy per proper volume. While the shell expands, the governing equations make this sum decrease. Both grids and two integrations put its endpoint value below $1.86\times10^{-9}$ of the energy needed to reach the barrier. Under continued regular expansion with nonnegative bulk mass and no further incoming source, that preparation cannot subsequently cross the barrier in the homogeneous classical model. [Energy inequality and its assumptions](joint-note.md) · [Independent evolution and energy accounts](late-check-note.md)

## Reproduce

Use a C++17 compiler and Python with NumPy and SciPy. The figure also uses Matplotlib. From this directory run `python -I -B verify.py`. It authenticates the numerical reference inputs, runs the linear and nonlinear checks, and compares the regenerated results with the saved records. Run `python -I -B figure.py --output oscillator-handoff.png` to regenerate the two-panel figure. [Linear calculation](linear_bound.py) · [Nonlinear calculation](rectifier.py) · [Continuous integration](../../.github/workflows/empty-mode-preparation.yml)

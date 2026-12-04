# Can a fast HDblast source charge an initially empty slow oscillator?

The late-release study assigned 0.0006 energy per emitter copy to a slow oscillator at launch. That amount worked for some phases. Here the slow oscillator starts with zero displacement, zero momentum and zero energy. We ask whether a conservative device could transfer the same amount from the fast source. We freeze the geometry, put the oscillators at the same position with a common clock, and close their radiation ports during preparation. All energies are local model energies per emitter copy and unit solid angle. [Late-release study](../HDBLAST_DYNAMIC_RESERVOIR_20261204/) · [Original donor energies](../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Original frequency and amplitude convention](../HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/native/check.py)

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

At the sixth donor zero crossing, the interaction energy and both interaction forces vanish. An ideal instantaneous disconnect at this point has zero switching work and preserves both momenta. A disconnect made at the fixed time $5\pi/\Omega_1$ instead would add about 0.00087 per copy at the higher coupling, more than the reference energy. With the same coupling and the same disconnect rule for both launch preparations, we obtain the following bare receiver energies.

| Coupling $\eta$ | Center | Positive offset |
| ---: | ---: | ---: |
| 0.90 | 0.00057742 | 0.00057181 |
| 0.96 | 0.00065701 | 0.00065063 |

At $\eta=0.96$ the sixth crossing occurs near model time 0.01143136 in both preparations. The slow oscillator has positive velocity and is still close to zero displacement. Its phase, defined by $\operatorname{atan2}(p_s,\omega_sY)$, is about $88.69^\circ$. A fourth-order symplectic integration independently reproduces the energy and time of the transfer. Replacing the even force law by the odd function $f(X)=X$ yields only about $6.3\times10^{-6}$ at the sixth donor zero. At this instant in the nonlinear run the fast donor also has substantial momentum. Substituting this state into a shell launch needs a new evolution of both emitters and the geometry. A physical mechanism would have to achieve a coupling of this strength, close and reopen the ports, and realize the disconnect. The calculation establishes that one conservative local model can prepare the energy. Whether its joint state yields a late radiation era is open.

## Reproduce

Use Python with NumPy and SciPy. From this directory run `python -I -B verify.py`. It authenticates the numerical reference inputs, runs the linear and nonlinear checks, and compares the regenerated results with the saved records. [Linear calculation](linear_bound.py) · [Nonlinear calculation](rectifier.py) · [Continuous integration](../../.github/workflows/empty-mode-preparation.yml)

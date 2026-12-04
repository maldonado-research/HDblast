# Can a static spring charge the slow mode from the original fast modes?

At fixed radius, the two originally displaced fast modes have about 0.978115 energy per copy and unit solid angle. Some successful late-release runs used 0.0006 at launch in the same units. If the slow mode starts empty and all the modes start at rest, a stable, time-independent spring joining their displacements gives it **at most 0.000006847** in the center preparation and **0.000006789** in the half-positive preparation. That benchmark energy exceeds these ceilings by factors of **87.63 and 88.38**. The inequality holds at every time, even arbitrarily close to the coupling at which a normal frequency tends to zero.

## The invariant

Use unit-mass canonical coordinates on one fixed proper clock. For an original mode with radius $r$, coordinate $Q$, momentum $P$ and native Hamiltonian $(rP^2+\Omega^2Q^2/r)/2$, set $q=Q/\sqrt r$, $p=\sqrt r P$. Let

$$
H=\tfrac12(p^Tp+q^TKq),\qquad K=K^T>0,\qquad \dot q=p,\quad \dot p=-Kq.
$$

The donor block is $K_{DD}$, the new slow mode is $s$, and $K_{ss}=\omega_s^2$. These are bare restoring forces with the link disconnected. The eigenvalues of the entire coupled $K$ are the squares of its *normal* frequencies. Only the total spring matrix must be positive definite. A coordinate cross term may have either sign.

Differentiate $J=(q^Tq+p^TK^{-1}p)/2$. The two terms cancel. With $e_s$ the coordinate selector, Cauchy–Schwarz gives $p_s^2=|(K^{1/2}e_s)^T(K^{-1/2}p)|^2\le K_{ss}\,p^TK^{-1}p$. Therefore, at all times,

$$
E_s^{\rm bare}=\tfrac12(p_s^2+\omega_s^2q_s^2)\le \omega_s^2J.
$$

Take $p(0)=0$ and $q_s(0)=0$. In an orthonormal eigenbasis of the donor block, let $E_j=\Omega_j^2 q_j(0)^2/2$. The initial interaction energy vanishes and

$$
E_s^{\rm bare}(t)\le \sum_j E_j\frac{\omega_s^2}{\Omega_j^2}
\le \frac{\omega_s^2}{\lambda_{\min}(K_{DD})}\sum_jE_j .
$$

Initial displacement signs, relative signs of the links and the number of donor modes do not affect these ceilings. A nearly singular positive definite $K$ does not increase $J(0)$ for this preparation. With initial velocities, the additional term $p(0)^TK^{-1}p(0)/2$ can grow sharply near loss of stability.

## Dependence on the strength of one spring

For one donor, set $K_{hh}=\Omega_h^2$, $K_{ss}=\omega_s^2$, $K_{hs}=g$, $\epsilon=\omega_s/\Omega_h\le1$ and $\kappa=|g|/(\Omega_h\omega_s)<1$. For $\kappa>0$, let $w_+\ge w_-$ be the coupled normal frequencies and $D=w_+^2-w_-^2$. With initial donor displacement $A$, the slow displacement is $A(g/D)[\cos(w_+t)-\cos(w_-t)]$ and its velocity is the derivative.

An upper envelope follows by maximizing over both phases independently. For the norm of the slow vector $(\omega_s q_s,p_s)$ the support function, apart from $|Ag|/D$, is the sum of the support functions of two ellipses. Writing $s$ for the squared sine of the support angle gives

$$
F(s)=\sqrt{\omega_s^2+(w_+^2-\omega_s^2)s}
    +\sqrt{\omega_s^2-(\omega_s^2-w_-^2)s},\qquad 0\le s\le1.
$$

This concave function is largest at $s=\min(1,(1-\epsilon^2)/\kappa^2)$. Squaring and normalizing by $2E_h$ gives the following dimensionless ceiling on $E_s/E_h$.

$$
B=\begin{cases}
\displaystyle\frac{\kappa^2\epsilon^2}{1+\epsilon^2-2\epsilon\sqrt{1-\kappa^2}},
&\sqrt{1-\kappa^2}\ge\epsilon,\\[6pt]
\epsilon^2,&\sqrt{1-\kappa^2}<\epsilon .
\end{cases}
$$

When $g=0$, transfer is zero. With $\omega_s=4$ and $\Omega_h=1511.7043847$, the envelopes for $\kappa=0.5$, $0.9$ and $0.99$ are $1.76\times10^{-6}$, $5.68\times10^{-6}$ and $6.87\times10^{-6}$. The absolute ceiling is $7.00143\times10^{-6}$ rounded upward. The second case applies only for $\kappa>0.9999964993$ at these frequencies. With incommensurate normal frequencies the two-phase supremum can be approached over unlimited time. A commensurate pair follows one closed curve and a finite interval may support a smaller transfer. At equal bare frequencies the general ceiling is one, consistent with resonant exchange under a nonzero coupling.

## Isolation and scope

Suddenly disconnecting $gq_hq_s$ while leaving the canonical state continuous requires externally supplied work $W_{\rm off}=-gq_hq_s$. Negative work returns energy to the switch. Positive work must be included in any closed energy budget. The instantaneous disconnection leaves $E_s^{\rm bare}$ continuous. A shaped time-dependent switch during evolution supplies the additional work $\int \dot g\,q_hq_s\,dt$ and changes the invariant. Different initial momenta, nonlinear interactions, velocity-dependent coupling, expansion and radiative driving also require their own dynamics. This result tests a proposed static charging mechanism for the slow oscillator. Preparing that oscillator in the cosmological model remains open.

## Numerical inputs and replay

The primary calculation puts all three modes on the same proper clock and uses the eightfold center and half-positive `U1` and `U2` of study #216. The two fast proper angular frequencies are 1511.7043847258083 and 6046.817538903233. Study #219 supplies the slow frequency 4 and target energy 0.0006. All energies refer to one copy per unit solid angle. [Original energy allocations](https://github.com/maldonado-research/HDblast/blob/fda58af38fae91810f85818c7d0968e2d235f787/research/HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Fast frequencies in the native replay](https://github.com/maldonado-research/HDblast/blob/fda58af38fae91810f85818c7d0968e2d235f787/research/HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/native/check.py) · [Original slow-mode test](https://github.com/maldonado-research/HDblast/blob/fda58af38fae91810f85818c7d0968e2d235f787/research/HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/emitter/check.py)

As a separate clock-convention sensitivity, take the high-frequency source clock rate $d\sigma/d\tau=N=0.9980004956632057$ frozen at its initial eightfold native value. The first row of the #216 `oct_mesh_center` source trace reports this as the `lapse` column at shell time zero. If the slow clock is $\tau$, the donor generator and donor frequencies are respectively $N E_j$ and $N\Omega_j$. In canonical unit-mass variables the donor rescaling is $q_{\tau}=q_{\sigma}/\sqrt{N}$, $p_{\tau}=\sqrt{N}\,p_{\sigma}$. The ceiling on common-clock slow energy then gains a factor $1/N$. This gives $6.861\times10^{-6}$ (center) and $6.802\times10^{-6}$ (half-positive) to four significant figures. A finite separated connector would require a dynamical propagation and energy-matching model.

Run `python -I -B linear_bound.py --output linear-results.json` with NumPy. The code checks the analytic envelope using independent numerical diagonalization, both signs of the spring, equal-frequency and uncoupled limits, physical common-time trajectories and a three-mode signed-coupling test.

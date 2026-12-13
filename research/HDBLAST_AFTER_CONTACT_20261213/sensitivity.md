# Recomputing the coupled evolution with a different subtraction scale

**The early electric work changes sign when the reference momentum is changed from one to the contact mass while the trial charge and incident signal are held fixed.** In both calculations the scalar keeps climbing through the earlier stopping times. The sign test concerns a small reversible contribution whose allocation depends on how the electromagnetic coupling is fixed.

Use the original two-term graph with $b_n(r)=\mathbf 1_{r\ge10^6}$ and all the geometry, cutoff, seed and incident choices of [the finite history proof](history.md). In a second calculation use the **constant** reference momentum $p_0=\mu$, the initial conformal mass. Put
$$
 Z_\mu=\frac{q^2}{6\pi^2}\log(K/\mu)=Z+\delta,\qquad
 .001939<\delta=\frac{q^2}{6\pi^2}\log(1/\mu)<.001942 .
$$
Replace $Z$ by $Z_\mu$ in the energy, current, mass derivative and shell equations simultaneously. In particular the wave equation is now
$$
 (1-Z_\mu)y'=(g-c)x-\mathcal J,\qquad
 \widetilde{\mathcal J}_\mu=\mathcal J-Z_\mu y' .
$$
Solve the initial acceleration equations again with this coefficient and evolve the fields and shell with the resulting state. A fixed trajectory is insufficient for this test.

## Why the two evolutions are controlled

The [finite contact construction](../HDBLAST_INITIAL_STATE_20261213/contact.md) and [shell bounds](../HDBLAST_INITIAL_STATE_20261213/logshell.md) use the estimate $.023<Z<.04$ after computing the subtraction coefficient. This interval still contains $Z_\mu$ on the entire stated cutoff range. In detail,

* The graph slope depends on the two trial accelerations and on the kinematics. The unmodified energy and current estimates on that trial box are unchanged. The output wave acceleration still divides by a factor above .96, and the gravity coefficient uses $\xi_\mu=3\epsilon Z_\mu\mu^2/(4\lambda^2)$ within the same bounds. The contact map remains a contraction with factor below .026. Use the same gap convention in both tests.
* The positive auxiliary energy $Q_+=D+(|x|^2+(1-Z_\mu)|y|^2)/2$ still obeys $Q_+'=g x\cdot y+M\alpha'$. The density shift is $-\xi_\mu H^2$ and the derivative term in gravity carries $2\xi_\mu(1+\widetilde E)$ as before. Thus the density, gravity, scalar and impulse inequalities used by the finite shell proof hold without enlarging their bounds. This step does not invoke an infinite-cutoff contact theorem.
* The incident and scalar enclosures, the bound on $|y'_0|$, and the nonlinear current and primitive errors in [history.md](history.md) therefore hold on the second solution. In the primitive use $\chi_{K,\mu}=G(0)-Z_\mu=\chi_K-\delta$. The bootstrap of $|y'|$ uses $1-Z_\mu>.96$. The terminal upper bound uses $1+\chi_{K,\mu}>.9997$, sufficient for $|y(T)|<3.3\times10^{-15}$. The lower bound is unchanged since $1+\chi_{K,\mu}<1.001724$. No equality of the two current histories enters these estimates.

In the work identity the leading coefficient is now $\chi_K-\delta$. The positive cosine quadratic form and the bounds on all errors are the same. At $T=20000$ the resulting enclosures are

| Fixed reference $p_0$ | Electric work divided by final electric energy |
|---|---:|
| $1$ | $0.00164$ to $0.00182$ |
| $\mu$ | $-0.000302$ to $-0.000119$ |

The second row means a net return of energy to the electric waves under this accounting over the specified interval. The identical margins in the proof do not assert identical errors. [The checker](sensitivity.py) verifies the changed inequalities after the original checks.

## Interpretation

The input $q=.303$, incident signal, seed and mass scales were kept numerically fixed while changing the finite local term. This compares two prescriptions before matching the electromagnetic response to a common physical calibration. For example the static electric coefficient $1+\chi_K$ becomes $1+\chi_K-\delta$. Matching a measured low-frequency charge or field normalization could require correlated changes of parameters. These calculations do not demonstrate a sign change at fixed measured physics. They show why the signed transfer in this split, taken alone, cannot diagnose irreversible heating.

# Can both chains be excited when only one signal escapes?

[Overview](README.md) · [Outgoing channels and notation](large.md)

**Yes.** At each finite gap the time-averaged probability of finding both chains in their continuous spectral bands is strictly positive. It is at most **0.172% of the guided probability**. The probability of two signals escaping to arbitrarily distant sites in the same outcome is zero.

These statements use the full-coupling model and input of [the packet proof](large.md), including $\delta=1/8$ and energies in $I=[4.98,5.02]$. They compare different measurements of the environment. A localized state involving the source and the remaining chain can contain a small excited component. This is called dressing.

## A bound on dressing

Consider escape down chain A. The remaining system has Hamiltonian $K_B$. Let $P=|g_B\rangle\langle g_B|$ and $Q=1-P$ on chain B. An open level $\beta$ of $K_B$ satisfies $\beta\le 5.02-49/8=-1.105$. Every vector $y$ in that eigenspace satisfies

$$
(QK_BQ-\beta)Qy=-QK_BP\,Py .
$$

On the range of $Q$ the chain energy is at least $49/8$. The kinetic energy is nonnegative, the bit contribution is at least $-1/4$, and the interaction has norm at most one. Hence $QK_BQ-\beta\ge 5.98$ there. Only the coupling on slab B mixes the two subspaces. In fact

$$
\|Q R_B g_B\|^2=1-(2w-1)^2=4w(1-w),\qquad w=63/64 .
$$

For nonzero $y$ one must have $Qy\ne0$. Otherwise $QK_BP\,Py=0$ forces $Py$ to vanish on B, since $X_B$ is invertible and $Q R_B g_B\ne0$. The projected spatial equation for $Py$ is then a finite system of second-order linear equations with bounded piecewise constant coefficients. Vanishing on a whole interval forces the solution to vanish everywhere by uniqueness and continuity of the field and its derivative. This contradicts $y\ne0$.

Consequently, with $c=2\sqrt{w(1-w)}/5.98$,

$$
\|Qy\|\le c\|Py\|,\qquad
0<\frac{\|Qy\|^2}{\|y\|^2}\le
\frac{c^2}{1+c^2}=\frac{39375}{22926031}<0.00172 .
$$

The same reasoning applies after exchanging the chains.

## From bound states to a packet

Let $Q_A,Q_B$ denote the two band projections. Let $\psi(\tau)$ be the exact evolving packet and $P_{\rm guid}$ its total outgoing probability in the two guided channels. Then

$$
0<
\lim_{S\to\infty}\frac1S\int_0^S
 \|Q_A Q_B\psi(\tau)\|^2\,d\tau
\le \frac{39375}{22926031}\,P_{\rm guid}.
$$

To prove this, use the outgoing decomposition in [equations (3)–(6)](large.md). The free term has both chains in their ground states, and errors vanishing in norm do not affect a mean of a bounded observable. In the A exit, write the outgoing state at A band energy $s$ as

$$
\sum_\beta e^{-i(s+\beta)\tau} y_\beta(s),
\qquad y_\beta(s)\in\operatorname{ran}\Pi_\beta(K_B).
$$

Keep all amplitudes at a degenerate level together. The sum runs over finitely many distinct levels. Averaging the squared norm after projection kills terms with different $\beta$, leaving $\sum_\beta\int_{\mathcal B}\|Q_B y_\beta(s)\|^2\rho(s)\,ds$. The corresponding unprojected sum is the A exit probability. Apply the bound above to each nonzero vector and repeat for the B exit. Cross terms between the two exits decay already before averaging, since on the double band they have an integrable amplitude and a phase containing the difference of the two continuous energies. The guided probability is positive at every finite gap by the packet proof. This proves both inequalities.

The result concerns a time average. Coherent terms need not vanish at an individual time. For a test of escape, one instead projects onto sites beyond a distance cutoff and takes late times before increasing the cutoff. Only the outgoing chain travels arbitrarily far. The remaining bound states have uniformly small tails, as shown in [the site expansion and escape argument](large.md).

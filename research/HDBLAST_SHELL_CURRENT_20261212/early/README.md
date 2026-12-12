# The budget already fails at 1% of the reference wave density

**The current would have to affect the earlier history well before the wave reaches its reference strength, or some other assumption must change.** We moved the test to a wave density of $10^{-27}$, one hundredth of the later reference. The wave amplitude scale is one tenth as large. The two readings of energy density add to **less than 18** for the wave and its entire reserve. The charged modes would require **more than 39.9** even after minimizing over incoming states. This is a separate test in new units. The two readings test simultaneous affordability. Their sum is not energy production.

The two earlier crossings precede the later reference by about $8.4\times10^{-17}$ seconds at the model scale. The test spans only about $3.73\times10^{-18}$ seconds immediately before each earlier crossing. We cannot identify the earliest discrepancy or predict the subsequent state. This extension was chosen after the [original test](../endpoints.md).

## Scale and hypotheses

Use [these checked interpolants](early.md), a separate fixed projection at the earlier crossing and the same physical species as before. Here $E_e=E_0/10$, $\Omega_e=\Omega/\sqrt{10}$, $\mu=m/\Omega_e<.906$, $s=\Omega_e L(t-t_e)$, $\alpha=a/a_e$. Densities are multiplied by $\alpha^4/E_e^2$. Use spatially averaged energy above the instantaneous negative levels and assume all excluded modes contribute nonnegative energy. The proof compares the homogeneous local Dirac model with the passive shell budget. It neglects magnetic deflection, escape, spatial gradients and collisions. Fixed comoving labels, continuum momentum weights and unitary evolution within the interval are required.

Over $-3200\le s\le0$ take $|\alpha-1|\le10^{-6}$, $.85\le v\le1.01$, $|dv/db|\le6\times10^{-5}$ with $v$ absolutely continuous and $db/ds=v/\alpha$. Here $v$ is the projected conformal field in the new units. Thus $D=\int v\,ds/\alpha>2700$. Include both spin blocks, $0\le l\le.8$ and initially negative longitudinal kinetic momenta $b_i=-k$ with $5\le k\le D-5$. Then $b_f=D-k$. These momenta are in units of $a_e\Omega_e$ for the comoving labels. This set extends much farther than the numerical restart band. The earlier and later comparisons do not require a shared state.

## Improving the bound away from the crossing

With $\sigma$ the Pauli matrices, use
$$
i\,d\psi/db=(l,\pm\mu\alpha,b)\cdot\sigma\,\psi/v .
$$
First replace $\alpha$ by one **only in the transverse mass term**. Keep the same $b,v$. The time integral of the perturbation in the generator bounds the propagator error by $3200(.906)10^{-6}/.999999$. The two endpoint eigenstates together change by at most $.906\times10^{-6}/R$, modulo phases, where $R=5$. Both errors together are less than .003.

Now $\rho=\sqrt{l^2+\mu^2}$ is constant. The comparison sweep freezes $v$ at the mode's $b=0$ value. The central interval $[-R,R]$ costs at most
$$
C_0=\frac{2d}{v_-^2}\left(\frac{R^3}{3}+\frac{\rho R^2}{2}\right),
\quad d=6\times10^{-5},\quad v_-=.85,\quad v_+=1.01,
$$
by the integrated operator norm as in [the original proof](../endpoints.md). Estimating the two outer regions just by the rotation of the instantaneous basis loses too much here. We can use cancellation of the rapidly changing phase.

Make a constant rotation around the longitudinal axis to put the transverse vector on the first axis. In a parallel-transported basis of instantaneous levels, remove their dynamical phases. On a positive outer interval $[R,B]$ the remaining propagator $U$ satisfies $U'=G U$. The generator has zero diagonal and conjugate off-diagonal elements with opposite signs, of the form $\pm K\exp(\pm i\Phi)$, where
$$
\omega=\sqrt{b^2+\rho^2},\qquad K=\frac{\rho}{2\omega^2},\qquad
\Phi'=2\omega/v .
$$
Indeed, the eigenbasis rotates by half the polar angle and the energy gap is $2\omega/v$. Write $f=K/\Phi'=\rho v/(4\omega^3)$. Divide each exponential term by its signed phase derivative times $i$ and integrate by parts in $\int G U\,db$. The boundary matrix has norm $f$, the term from differentiating its coefficient has norm $|f'|$, and $\|U'\|=K$. Consequently, with $U(R)=I$,
$$
\|U(B)-I\|\le f(B)+f(R)+\int_R^B (|f'|+fK)\,db .
$$
Use $\int_R^B|f'|\,db\le\rho d/(8R^2)+(\rho v_+/4)(\omega_R^{-3}-\omega_B^{-3})$. This cancels the upper endpoint allowance when added to the boundary estimates. Bounding the last integral by $\rho^2v_+/(32R^4)$ gives the single-tail cost
$$
T_0=\rho v_+/(2R^3)+\rho d/(8R^2)+\rho^2v_+/(32R^4).
$$
The same estimate holds on negative intervals by reflection and for the comparison sweep to infinity. The phase-removed limits exist since $K$ is integrable. No derivatives of $v$ beyond the first are needed.

## Integrating an amplitude floor

The two physical tails, the two infinite comparison tails, the central error and the mass approximation together cost less than $\delta=.033$ in transition amplitude using $\rho<1.21$. Use the standard whole-line Landau–Zener modulus and take $A=(355/113)/(2v_-)$, $c=.906^2$, $z=l^2$. Then
$$
\sqrt P\ge\exp[-A(c+z)]-\delta>0,\qquad 0\le z\le.64 .
$$
As in [the two-time minimization](../endpoints.md), each block therefore costs at least $2k(D-k)P/D$ in the sum of endpoint energies, for any allowed initial state. With $q=.303$, both spins and $z_m=.64$, the integrated lower bound is
$$
\frac{q^2}{2\pi^2}\left(\frac{2700^2}{3}-2R^2\right)
\frac12\int_0^{z_m}\left(\exp[-A(c+z)]-\delta\right)^2dz>39.9 .
$$
We dropped a positive endpoint term in the longitudinal integral. [The rational checker](cost.py) integrates the exponentials analytically, enclosing each exponential with consecutive Taylor polynomials using the sign of the remainder. It also repeats the estimate in eight transverse annuli, retaining a gap bound for each. These simpler piecewise floors give more than 34.7 over all eight and more than 21.2 over the first four. Even the latter exceeds the budget of 18.

## Independent numerical check

[The spinor calculation](spin.py) solves the complex two-level equation directly using the actual interpolated radius and projected field. It places the zero of $b$ at $s=-3180,-1600,-20$ separately. It propagates from zero to each end of $[-10,10]$ in $b$, simultaneously solving $ds/db=\alpha/v$. The overlap of the incoming negative and outgoing positive eigenstates transported back to the common center gives the transition amplitude in modulus. This tests **finite central passages** only. It does not integrate through the full outer tails or establish the inequality.

Across four histories, two spin signs, three times and eight transverse momenta, the 192 sampled amplitudes exceed the indicated annular floors. The smallest is about .078 at $l=.8$. Tightening the DOP853 relative tolerance from $2\times10^{-9}$ to $2\times10^{-11}$ changed the amplitudes by less than $2\times10^{-9}$. The proof above is independent of these samples.

Run the three scripts early.py, cost.py and spin.py with isolated Python as in the [study instructions](../README.md). [The sample output](spin.json) records each set of eight amplitudes in increasing $l$ from .1 to .8. The assumed material content and the state preparation at still earlier times remain open.

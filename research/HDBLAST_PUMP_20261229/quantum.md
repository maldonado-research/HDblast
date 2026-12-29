# Can one quantum pump afford the predicted field state?

[Certificate](budget.py) · [Bounds](budget.csv) · [Independent spectrum check](spectrum.md) · [Inputs](start.csv) · [Field coordinates](modes.csv)

**At coupling 10, no joint quantum state in the model below has both the simulated energy allowance and the simulated pure field marginal.** This holds for both preparations A and B at the common radius 3.05, on every tested mesh. Even the pump means are free to change. This is a test of an exact quantum interpretation of a semiclassical result.

## Hypothesis being tested

Replace the homogeneous classical degree of freedom in the [unforced model](action.md) by one canonical pair $[Y,P_Y]=i$. Retain the same finite set of real oscillators and the same instantaneous subtraction as a function of the pump. Use the semibounded quadratic form of
$$
 \mathcal H=\tfrac12(P_Y^2+Y^2-1)+h(Y^2),\qquad
 h(s)=\tfrac12\sum_{ni}[\pi_{ni}^2+(n^2+100s)q_{ni}^2-\sqrt{n^2+100s}].
$$
The index $i$ runs from 1 through $n^2$. Each $h(s)$ is positive semidefinite. Let $G=\inf\operatorname{spec}\mathcal H$. Test the allowance $\langle\mathcal H\rangle-G\le H$ in the same conformal units as the simulation. Shifting the entire Hamiltonian by a constant has no effect. This calibration to the interacting ground is a choice. A quantum launch could supply different work. The test neither quantizes the incoming shells nor infers this allowance from an observation.

The target $|\psi\rangle$ is the centered product of pure squeezed oscillators represented by the saved decimal coordinates $z_n$. Take those decimals as exact numbers for the certificate. Write $Q_n=|1+z_n|^2/[2n(1-|z_n|^2)]$ and $P_n=n|1-z_n|^2/[2(1-|z_n|^2)]$. Fixing the exact pure marginal forces a product with the pump, since the complementary field subspace then has zero probability. This holds also for a mixed joint state.

| Levels | Lower bound on target energy | Upper bound on $G$ | Required above $G$, at least | Allowed $H$, below |
|---:|---:|---:|---:|---:|
| 128 | 9.958 | 6.213 | 3.745 | 2.923 |
| 256, both radial meshes | 10.633 | 6.500 | 4.133 | 2.923 |
| 512 | 11.285 | 6.780 | 4.505 | 2.923 |

The weakest excess over budget exceeds 0.82. These are conservative inequalities. The [second computation](spectrum.md) estimates the constrained minimum by expanding in harmonic oscillator functions. It checks the direction and size of the inequalities without using the comparison function below.

## Lower bound for an arbitrary pump

Define $u(s)=\langle\psi|h(s)|\psi\rangle$. For the exact target, the remaining one-dimensional operator has potential
$$
 U(s)=(s-1)/2+u(s)=C+Ds-\tfrac12\sum_n n^2\sqrt{n^2+100s},
$$
where $C=(-1+\sum_n n^2(P_n+n^2 Q_n))/2$ and $D=(1+100\sum_n n^2 Q_n)/2$. We prove a slightly stronger comparison that also controls imperfect targets. Reduce $h(s)$ by multiplying it by $\lambda(s)=\min(1,S/s)$ for $S=0.4$, with $\lambda(0)=1$. This only lowers the operator.

Take an odd log slope $W(Y)=Y f(Y^2)$ on the inner interval and continue it as $\operatorname{sign}(Y)\sqrt S f(S)$ outside. Set $f(s)=(a+bs)/(1+cs)$ with the [tabulated constants](budget.py). The one-dimensional kinetic form is bounded below by $(W'-W^2)/2$, by completing the square in $\|(\partial_Y+W)v\|^2$. Continuity of $W$ prevents a boundary term at the join. The inner lower function is
$$
 B(s)=U(s)+\tfrac12[f+2sf'-sf^2].
$$
Its second derivative is bounded above by
$$
 1250\sum_{n=1}^M\frac1n+S\,(b-ca)\,[6c^2+2cf(S)].
$$
Indeed the extra derivative is $5f''/2+sf'''-2ff'-s(f'^2+ff'')$. On a grid of spacing 0.001, subtract the displayed upper bound times the squared spacing divided by eight from the minimum endpoint value. This is the one-sided linear interpolation error.

For the exterior the code bounds $S u'(S)$ below by at least the lower estimate of $u(S)$ used in the table. Convexity then gives $\lambda(s)u(s)$ at least that estimate for $s\ge S$. Thus the tail lower value is bounded using $U(S)-S f(S)^2/2$, with the exterior derivative of $W$ equal to zero. All these checks use integer square roots with a unit of $10^{-20}$ and rational arithmetic. Constants are rounded downward. Frequencies in the subtracted energy are rounded upward.

## An upper bound on the actual ground energy

Choose a real Gaussian pump with variance $T=0.0327$. At each $Y$ use normalized oscillator ground states of frequencies $r_n=\sqrt{n^2+100(d+Ls)}$ with $d=0.0193$, $L=0.464$, $s=Y^2$. The joint trial function is correlated. Differentiating the conditional states costs energy. The normalized expectation is
$$
 \frac{1}{8T}+\frac{T-1}{2}+
 \mathbb E_T\sum_n n^2
 \left[\frac{(\omega_n-r_n)^2}{4r_n}+\frac{625L^2s}{r_n^4}\right],
 \qquad \omega_n=\sqrt{n^2+100s}.
$$
A real normalized Gaussian has derivative norm squared $(\partial_Y\log r_n)^2/8$, and its derivative is orthogonal to it. This gives the second contribution after applying the kinetic prefactor. Dropping it would invalidate the upper bound.

On the positive half-line through 1.2 use bins of width 0.001. After rationalizing the first term, the factors multiplying $((1-L)s-d)^2$ and $s$ are positive decreasing functions. Use their left values rounded upward, and the larger numerator endpoint. Bound the unnormalized Gaussian above on the left and below on the right, discarding the tail only in the denominator. For the numerator tail use $I_0\le T\exp(-y^2/(2T))/y$ and $I_j=T y^{j-1}\exp(-y^2/(2T))+(j-1)TI_{j-2}$ at $y=1.2$ for $j=2,4$. Here $I_j$ integrates the unnormalized Gaussian times $Y^j$ from $y$ to infinity. The dropped cross term in the squared numerator is negative. The code uses 60-digit decimal exponential evaluation, padded by at least $10^{-20}$ on both sides over exponents of magnitude below 23. The remaining bounds use integer and rational operations.

## How close could a mixed state come?

Let $\epsilon=1-\langle\psi|\rho_\chi|\psi\rangle$. The target/complement coupling of the reduced operator is bounded by the largest standard deviation in the target of $h(0)$, $h(S)$ and $h(S)-h(0)$. The scalar subtraction has zero off-diagonal matrix element. The other terms are affine in $s$, hence the off-diagonal vector interpolates between the first two endpoints, then between the second and the third after multiplication by $S/s$. For each oscillator the first two variances are $[(P_n+\omega_n^2 Q_n)^2-\omega_n^2]/2$, using purity. The third is $(40 Q_n)^2/2$. Independent variances add.

Call the resulting upper norm $B_*$, the target lower bound $l$ and the trial upper bound $v$. Projecting a purification and using Cauchy–Schwarz gives
$$
 v+H\ \ge\ \langle\mathcal H\rangle
 \ \ge\ (1-\epsilon)l-\epsilon/2-2B_*\sqrt\epsilon.
$$
We used the loose lower bound $-1/2$ on the complement. Consequently
$$
 \epsilon\ge\left(\frac{l-v-H}{2B_*+l+1/2}\right)^2.
$$
The weakest certified floor here is only **0.000005900**. A large energy deficit for an exact pure target does not establish a large distance from every affordable state. Small departures could still reproduce local responses. Additional pump modes, different subtractions, a different work budget and a quantum launch require new tests.

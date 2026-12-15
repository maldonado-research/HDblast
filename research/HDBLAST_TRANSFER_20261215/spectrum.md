# Does the gain survive a spread in energy mismatch?

[Detuning](detuning.md) · [Smooth pulse](pulse.md) · [Numerical check](spectrum.py)

A source prepared at a particular mismatch can leave **more** pairs after scattering. Averaging over a centered Gaussian or Cauchy distribution gives the opposite sign at fourth order in the production amplitude. This holds at every scattering strength when the two interactions are switched on and off together. The observable is the number of pairs left after the interactions cease. We average counts across preparations, with a fixed mismatch parameter during each preparation. The distributions are examples. No observed mismatch spectrum is assumed.

## Observable and hypotheses

Use two distinguishable conversion families with initially empty daughters. In one scattering block the two incoming fermions couple reversibly to a redirected pair. The normalized coupled direction has return amplitude $\cos(y[\theta(s)-\theta(u)])$ from $u$ to $s$, with $y>0$, $\theta(t)=\int_0^t\kappa(v)\,dv$ and nonnegative envelope $\kappa$. Fixed scattering directions and phases are assumptions. Production in family $i$ has amplitude $\epsilon h_i(t)$, with

$$
 h_i(t)=g(t)e^{i\Delta_i\tau(t)},\qquad F_i(t)=\int_0^t h_i(v)\,dv.
$$

Take a common nonnegative production envelope $g$ and a common nondecreasing phase function $\tau$, for example $\tau(t)=t$. Both interactions vanish after readout time $T$. Assume bounded continuous envelopes on $[0,T]$, allowing piecewise smooth switching. Write

$$
 p(u)=\tfrac12[h_1(u)F_2(u)+h_2(u)F_1(u)],\quad
 q(s)=\tfrac12\sum_{i\ne j}h_i(s)[2F_j(s)-F_j(T)].
$$

Relative to the same source without scattering, the fourth-order change in the mean pair count uses the block factor

$$
 J=-2\operatorname{Re}\int_{u<s}\overline{q(s)}p(u)
 [1-\cos(y[\theta(s)-\theta(u)])] \,du\,ds .
$$

The two orders of emission give $p$. In $q$, the term $2p$ comes from the two-pair probability. The endpoint terms come from interference with the amplitude returning to one pair. In the two-family model with the momentum filters, the coefficient per mean initial donor is $2f\,\mathbb E[J/C]$ with $y=|\lambda|\sqrt C$. Here $f$ is the common donor filling, $C$ is the incoming convolution in the detuning calculation and $\lambda$ is the scattering coupling. Assume the spectral conditions below hold for the mismatch law conditional on each pair of production records. The remaining positive weights then preserve the sign.

## A sufficient condition at arbitrary scattering strength

Suppose $g=r\kappa$ with $r\ge0$ bounded and nonincreasing. This includes any common pulse $g=\kappa$. Let $R=\tau(T)-\tau(0)$ and $\phi(x)=\mathbb E\cos(\Delta x)$. Require $\phi$ nonnegative and nonincreasing on $[0,2R]$. Two cases suffice.

* With a **shared** mismatch $\Delta_1=\Delta_2=\Delta$, put $d=\phi(2R)$.
* With **independent, identically distributed** symmetric mismatches also require $\phi(a+c)\le\phi(a)\phi(c)$ for nonnegative $a,c$ with $a+c\le 2R$. Put $d=\phi(R)^2$.

These conditions hold for centered Gaussian and Cauchy laws, with $\phi(x)=e^{-\sigma^2x^2/2}$ and $e^{-\gamma |x|}$ respectively. Write $J_0$ for the resonant result at the same envelopes. Then

$$
 \boxed{\mathbb E J\le d J_0\le0.}
$$

For a common pulse of exposure $X=\int_0^T g>0$ the change of variable to exposure gives

$$
 J_0=-X^4\left[\frac16+\frac{2\sin z}{z^3}
 -\frac{4(1-\cos z)}{z^4}\right]<0,\qquad z=yX>0.
$$

The strict sign also follows from the proof below. Thus any finite positive width of either centered law gives a strictly negative coefficient. The estimate concerns weak production. It gives no universal sign for finite production strength, a specified cosmological spectrum or momentum-dependent phases in the scattering vertex.

## Proof by ordering the four production times

Expand the two primitives in $\overline{q(s)}p(u)$ and sort all four times as $t_1<t_2<t_3<t_4$. Write $a,b,c$ for the three consecutive gaps in $\tau$. Define $W_{ij}=1-\cos(y[\theta(t_j)-\theta(t_i)])$. The real phase averages $K_1,K_2,K_3$ correspond to the conjugate pair of times being $\{1,4\},\{2,4\},\{3,4\}$ respectively. Symmetrization over families makes the last average invariant under swapping those two times. The four possibilities for the time in the signed primitive $2F_j(s)-F_j(T)$ give

$$
 -\tfrac12\mathbb E J=\int_{t_1<\cdots<t_4}
 \left(\prod_i g(t_i)\right)
 \big[W_{34}(K_1+K_2)+(W_{24}-W_{23})K_3\big] \,d^4t .
$$

In the shared case the averages are $\phi(c-a),\phi(c+a),\phi(a+2b+c)$. In the independent case put

$$
 U=\phi(a)\phi(c),\qquad V=\phi(a+b)\phi(b+c),\qquad
 Z=\phi(b)\phi(a+b+c).
$$

The averages are $(U+V)/2,(U+Z)/2,(V+Z)/2$. The extra condition ensures $U\ge Z$ and monotonicity gives $U\ge V$. In both cases $K_1+K_2\ge2K_3$, $K_3\ge d$, and $K_3$ is nonincreasing in $t_3$ at fixed $t_1,t_2,t_4$.

The criterion also allows $\Delta_i=\Delta_0+\delta_i$ with independent common and residual components obeying the respective conditions. Each $K_j$ factors into the shared and independent averages because the residual characteristic functions are real. Each of the first two shared averages is at least the third, so the same inequalities hold with $d$ the product of the two bounds. This covers centered Gaussian pairs of equal variance and any correlation in $[0,1]$. For the shared case alone, even a one-sided law obtained by replacing $\Delta$ by $|\Delta|$ gives the same real averages.

Subtract the resonant bracket multiplied by $d$. The difference is bounded below by $(K_3-d)(2W_{34}+W_{24}-W_{23})$. In the integral over $t_3$ use $v=y[\theta(t_3)-\theta(t_2)]$, $B=y[\theta(t_4)-\theta(t_2)]$, so $g(t_3)\,dt_3=r(t_3)\,dv/y$. Flat segments carry no production weight. The multiplier $r(t_3)(K_3-d)$ is nonnegative and nonincreasing. The remaining factor is

$$
 2[1-\cos(B-v)]+\cos v-\cos B.
$$

Its integral from $0$ to $u$ is

$$
 2u+\sin u-(u+2\sin u)\cos B-2(1-\cos u)\sin B.
$$

This is positive for $u>0$. Indeed $2u+\sin u>0$, and its square exceeds the sum of the squares of the two oscillating coefficients by $D(u)=3u^2-7+8\cos u-\cos^2 u$. Here $D(0)=D'(0)=0$ and $D''=4(1-\cos u)^2$. Integration against any nonnegative nonincreasing weight therefore gives a nonnegative result, by superposing intervals starting at zero. The same argument with weight $r$ proves the resonant sign, strictly for a nonzero common pulse.

For total scattering angle at most $\pi$, all the terms $W_{34},W_{24}-W_{23}$ are nonnegative. In that regime it is enough that each phase average be nonnegative. No relation between the switching envelopes is needed. This covers any joint mismatch law with nonnegative real characteristic function at the sampled arguments.

## Finite source in a fixed box

Suppose a single $\Delta_i$ applies to all production channels of family $i$ in each preparation. A sufficient bound for a nonzero production coupling follows without any moment assumptions on the mismatch law. In the two-family box of volume $V$ the initial donor number is at most $2V$ and the pair count $N$ has norm at most $2V$ on the corresponding conserved sectors. Put $M=\|A+A^\dagger\|$ on those sectors, with $A$ the sum of both unit-strength production operators. The instantaneous production operator with phases has the same norm before multiplying by $g(t)$, by conjugating with the two boson number rotations. The interaction picture of scattering also preserves this norm and $N$.

Set $z=2|\epsilon| M\int_0^T g$. An order-$n$ nested commutator in either expectation has magnitude at most $2V z^n/n!$ after time integration. In the difference the constant and quadratic terms cancel. Odd orders vanish by conjugation with $(-1)^N$. Thus for the averaged difference per mean initial donor,
$$
 \left|\mathbb E\,\delta Y-\epsilon^4 G_4\right|
 \le \frac{2 e^z z^6}{720 f},\qquad G_4=2f\mathbb E[J/C].
$$
The sign persists when the right side is smaller than $|\epsilon|^4 |G_4|$. This gives a nonempty interval near zero whenever $G_4\ne0$ in a fixed box. The interval may shrink with volume.

## What the spectral condition changes

For the [smooth pulse](pulse.md) with $g=\kappa=\sin^2(\pi t)$ on $[0,1]$, a fixed mismatch $4\pi$ can produce a positive gain. Its real characteristic function $\cos(4\pi x)$ changes sign. The same pulse with a centered Gaussian or Cauchy distribution instead gives the negative coefficient above. Smoothing alone does not explain the sign.

For example, the block frequency $y=10$ gives total scattering angle 5, beyond the small-angle criterion. With the same smooth pulse, unit scale for each centered distribution and $\tau(t)=t$, numerical integration gives the following values.

| Mismatch law | Block coefficient $\mathbb E J$ |
|---|---:|
| Resonance | −0.00917121 |
| Fixed $4\pi$ | +0.00008414 |
| Shared Gaussian | −0.00853272 |
| Shared Cauchy | −0.00665191 |
| Independent Gaussian | −0.00852243 |
| Independent Cauchy | −0.00590888 |

Run `python3 -I -B spectrum.py` for a check with this pulse. The script compares the original complex triangle with the ordered formula for selected mismatches, checks the resonant expression and integrates both centered distributions for shared and independent draws. These are numerical tests of the algebra. The inequalities use the proof above.

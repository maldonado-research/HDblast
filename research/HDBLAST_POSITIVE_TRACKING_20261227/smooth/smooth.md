# Can the source start with a finite frequency spread?

[Study](../README.md) · [Arithmetic](check.py) · [Original reserve](../pressure/pressure.md) · [Comparison](../baseline.md)

## A startup obstruction for amplitudes

Suppose the input power per area is the squared norm of an amplitude in a fixed Hilbert space. It may be a vector over many modes or a mean-square random amplitude. The assertion below concerns that convention. The norm is continuous from zero at launch. Finite second spectral moment requires a square-integrable time derivative, by Parseval with angular frequency. Such an amplitude $A$ obeys
$$
 \|A(s)\|^2\le s\int_0^s\|A'(t)\|^2dt=o(s).
$$
The original launch has $J(s)=c s^2+O(s^4)$ with $c=25\pi^2J_0(0)>0$. At equal branch outputs the input power must be $P=J+3\tau J'/2=3\tau c s+O(s^2)$ for every positive shorter lifetime. This contradicts the estimate. More generally, from empty, the inventory cannot exceed $\int_0^s P(t)dt=o(s^2)$, while any mix of fixed exponential lifetimes bounded below by $\tau>0$ needs inventory at least $\tau J$. Angular redistribution across the inputs cannot fix this startup.

For the matched powers, $|(\sqrt P)'|^2\sim3\tau c/(4s)$, a logarithmic divergence even for one real envelope. The issue is local. Tapering the signal off later cannot remove it. Both the original and the clipped feeds have this problem. Positive powers and finite mean energies alone do not guarantee a finite second spectral moment. Preloaded storage, a prompt path or a different start can evade the proof.

## Causal change to the launch

Average the corrected input intensities at fixed $q$ with
$$
 k_d(u)=\frac2d\sin^2(\pi u/d),\quad 0<u<d,\qquad
 \langle X\rangle(s)=\int_0^d k_d(u)X(s-u)\,du .
$$
Use $0<d\le10^{-5}$ and $0<\tau\le0.00016$. Extend all currents by zero and the source density by its initial constant before zero. This is a programmed input, using only past values. There is no third store. The two linear release laws commute with this averaging. Hence the new emitted power and mass density are $\tilde J=\langle J\rangle$ and $\tilde\Sigma=\langle\Sigma\rangle$. The emitted power changes. Both the reference and the tested feed use that same changed power history. In particular $\tilde J\sim c\pi^2s^5/(15d^3)$ at launch. The support length $d$ is a new parameter, distinct from the steering lag and the two radiation lifetimes.

For any nonnegative integrable intensity $h(s,q)$ take $A=\sqrt{\langle h\rangle}$. Cauchy–Schwarz gives
$$
 |\partial_s A|^2 \le \int_0^d |(\sqrt{k_d})'(u)|^2h(s-u,q)\,du .
$$
One may first replace the square root by $\sqrt{\langle h\rangle+\epsilon}-\sqrt\epsilon$ and pass to the weak derivative. For the Fourier test only, continue the unsmoothed input by zero beyond age 0.8 and keep the entire smoothed tail. Integrating over time and angles, the squared derivative norm divided by squared amplitude norm is at most $\pi^2/d^2$. The physical balance below is tested only through age 0.8. The sine minimizes this kernel bound among unit-norm square roots vanishing at both endpoints by the Dirichlet Poincaré inequality. At $d=10^{-5}$ the root-mean-square angular frequency about zero of this real envelope is at most $314160$ in inverse model time. Infinite spectral tails are allowed.

An envelope can have the right intensity while a specific port selector would require additional frequencies. The proof does not implement multiplet switching, construct a field with a prescribed carrier spectrum, or bound the work, noise or returning radiation of a wave scatterer. A frequency computed for an envelope should not be interpreted as a measured photon energy.

## Recompute the nonlinear pressure

Use the symbols of the [pressure proof](../pressure/pressure.md), with $D_J=J\bar d$ the outgoing cosine-deficit current and $H=J_0-J+D_J$. Tildes denote recalculation in the smoothed state. For example $\tilde b=A-2e\tilde\Sigma$ and $\tilde K=e/(6\tilde b)$. Since $J_0(\Sigma)=g\Sigma-8\Sigma^2$, the junction requires
$$
 \tilde H=\langle H\rangle+8\,{\rm Var}(\Sigma),\qquad
 \tilde V_*=\tilde K\tilde H,\qquad
 \tilde V=\tilde V_*-\tau\tilde J/2,\qquad
 \tilde U=\tilde\Sigma-\tilde V_*-\tau\tilde J .
$$
Variance and covariance refer to the kernel at that age. The extra variance is positive or zero. Dropping it changes the junction. For any sampled age, $\beta=\tilde K/K=b/\tilde b$ satisfies $|\beta-1|\le0.56d$ since $|\Sigma'|=J<0.205$ and $b>1.33$. The unaveraged margin above $R=5\times10^{-6}$ exceeds $1.5\times10^{-7}$ in this range, including negative ages. Therefore
$$
 \tilde V\ge (1-0.56d)(R+1.5\times10^{-7})-0.56d\,\tau\tilde J/2
 > R+1.49\times10^{-7}.
$$

For the rates, $0\le H\le0.205$. The pressure bounds give $|p_e'|<1.8$ using the unrounded turn-on estimate, $|V_*'|<1.01$ and $|H'|<8$. Differentiation gives exactly
$$
 \tilde V_*'-\langle\beta V_*'\rangle
 =\tilde K\left[-16\,{\rm Cov}(\Sigma,J)
 +2e\left(\langle JH/b\rangle-\tilde J\tilde H/\tilde b\right)\right].
$$
The covariance is bounded by $0.205d\,\tilde J$. Bound the difference of each sampled $H/b$ from $\tilde H/\tilde b$ by $8d/1.33+0.205(3.6)(0.205)d/1.33^2+8(0.205d)^2/1.33$. The absolute right side is below $6d\,\tilde J$ at positive current. This retains the factor of current at launch. Thus $|\tilde p_e'|<1.801$, and $|\tilde p_e|\le\tilde\Sigma$ follows from $\tilde U>0$ and $\tilde V_*\ge0$.

Through age 0.05, $w'/w\ge15$ when the current is positive. The launch formula in the pressure proof gives $V_*'\le-2J$ there, $J'\ge0$ and the actuator is idle. Thus $\tilde V'\le0$. Thereafter use $V_*'\le0.0341J$, $J'\ge-2.56J$, and the unchanged actuator loss $D_a\le0.00254\tilde J$ because all sampled ages have $J>0.13$ when steering is active. Then
$$
 \frac{\tilde V'+D_a}{\tilde P}\le
 \frac{0.0341(1+0.56d)+6d+2.56\tau/2+0.00254}{1-3(2.56)\tau/2}<0.037,\qquad
 \tilde P=\tilde J+3\tau\tilde J'/2 .
$$

## Capacity after averaging

For every sampled age $|\tilde U-U|\le1.4d$ by the bounds on $J,V_*',\beta$, $|J'|<4$ and the variance term. Thus $\tilde U>0.75(0.064)-1.4d$ and $\tilde U\le0.203$. These keep the [thermal port](../capacity/capacity.md) temperature range. Each branch's required fraction is below $0.441(1+1.4d/\tilde U)^{5/2}<0.442$, under the available 0.4745. We do not impose the optional uniform reduction here.

At age $s\ge0.05$, all contributing $w>0.49$ and widths are at least $0.9999 f(s)$ since $f'/f<3.84$. The union of supports has length below $1.252 f(s)$ from $|\ell'|/f<98$. In the normalization of the port proof, the total input demand in each branch exceeds $24(0.49)(1-2\tau\cdot2.56)(0.9999) f(s)/2.02>5.6 f(s)$. This uses $\tilde U\le\Sigma(s-u)$ for all contributing ages, which follows from $\tilde\Sigma-\Sigma(s-u)\le0.205d$ and $\tilde V_*>R$. The one partial degree per angle then costs at most $0.0121(1.252) f(s)$. The same ideal switching argument gives a local entropy excess above 0.062, adequate for the 0.037 requirement. At earlier ages the unity bound suffices.

## Which time is being compared?

Take the target $\langle J\rho\rangle$. The [corrected upper bounds](../upper/upper.md) still hold. The unaveraged error is zero through 0.52. Averaging its norm cannot increase the integrated numerator on $[0.52,0.80]$, while the denominator cannot shrink because $J$ is decreasing there and on the short prehistory. The [original-feed lower bounds](../baseline.md) also hold. The universal lower bounds for the sharp target are a separate test.

A second comparison uses $\tilde J(s)\rho_{s-d/2}$, the direction profile at the mean lag. This changes each error bound by **less than one ppm**. Here are details of the alignment estimate.

Write $y=(q-\ell)/f$ and $\rho=A(y)/f$ with $A(G(u))=1/G'(u)$ extended by zero. Both $A$ and $A'$ vanish at the outer edges. Then $\|A'\|_1<2$. On the lower half $A'$ equals
$$
 \frac{x}{36(x^2+1/24)^3}
 \frac{1-(x/z)^5}{[1+(x/z)^2/(1+24x^2)]^3},\qquad x=u^{1/3},\quad z=(1-x^3)^{1/3}.
$$
The first factor rises to a maximum below 21 at $x=1/\sqrt{120}$ and then falls. The second decreases from one to zero. Positive variation is therefore at most 21. Symmetry gives $\|A''\|_1\le84$. No endpoint delta functions occur.

Let $p=f'/f,\ r=\ell'/f,\ v=r+py$. On all comparison ages $|p|<4, |p'|<1, |v|<103$. The [steering speed bound](../capacity/capacity.md) gives $(a')^2\le0.004(4\pi/0.124)^2a$ and $|a''|<11$. Thus $|\ell''|<9$ by differentiating $[a(2-a)]^{3/2}$ and $|r'|<46000$ using $f>0.000199$ when steering and zero edge velocity beforehand. At fixed angle
$$
 f\partial_s\rho=-pA-vA',\qquad
 f\partial_s^2\rho=(p^2-p')A+(3pv-r'-p'y)A'+v^2A'' .
$$
The respective norms after integration over $dq$ are at most 210 and $10^6$ for the derivatives of $\rho$. Expand about $s-d/2$. The linear term averages to zero with constant weight. Because $|J'|\le2.56J$ and $\max J/\tilde J<1.001$ on the kernel, the remaining TV error is bounded by
$$
 1.001(10^6/4+2.56\cdot105)\,d^2\left(\frac1{12}-\frac1{2\pi^2}\right)<10^{-6}.
$$
The last factor times $d^2$ is the variance of the filter. These estimates concern a matched or lag-aligned comparison. There is no promise of sub-ppm tracking at zero lag.

Run **python3 -IB smooth/check.py** from the study directory for the rational inequalities.

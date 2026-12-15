# Can the visible energy wait before joining the bath?

[Study guide](README.md) · [Thermal model](first.md) · [Cooling proof](cooling.md) · [Reproduce the comparisons](delay.py)

**Yes, within an energy transfer model.** At mass spread and width parameter both equal to $10^{-4}$, the exclusion of 99% visible energy through expansion factor **113** survives even if the thermal bath stays empty throughout the first 0.008 e-fold. One sufficient condition is that transfer to the bath then runs at least 200 times the Hubble rate for the next 0.002 e-fold. Those rates are chosen for a sensitivity test. The calculation does not predict them.

## 1. Two parts of the visible energy

Retain the [single production shell, normal jump and thermal generator](first.md), including the split masses and $\eta=10^{-4}$. Use the shared channels, no incoming pair coherence, empty initial heavy sector and the continuum of momenta or a cutoff at least as large as the tested expansion factor. Set $n=\log a$. Split the total comoving visible energy $V=B+U$ into a thermal part $B$ and an inactive part $U$. Both are initially zero and redshift as radiation. Only $B$ fixes $T=t_c B^{1/4}/a$ and participates in the inverse rates. Use the same signed power $P=V'$ as in the thermal model, evaluated at this new temperature. For a prescribed nonnegative, piecewise continuous, locally bounded rate $\lambda(n)$ per e-fold, take
$$
 U'=P_+-\lambda U,\qquad B'=\lambda U-(-P)_+,\qquad x_+=\max(x,0).
$$
All positive **net** power goes into the inactive component first. Only the thermal component pays a net loss. The 99% test counts both as visible and excludes the fixed hidden radiation from its denominator.

This is a phenomenological prescription for the net energy, with the positive and negative microscopic contributions already combined in $P$. It does not follow individual emissions or describe the scattering of the inactive particles. In particular the prescription does not check that a nonthermal distribution can realize the assumed rates. The thermal fraction still equilibrates instantly within itself.

The [solution proof](solution.md) extends by including $U$ as a fourth history. Use $(V-U)_+$ in the temperature on trial histories. Update $U$ by integrating $P_+(u)$ against $\exp[-\int_u^n\lambda(v)\,dv]$ from zero to $n$. Taking positive parts is Lipschitz and the kernel is bounded by one, preserving the short-interval contraction and the high-momentum estimates. Thus $U\ge0$. When $V-U\le0$ the cold power is nonnegative and $(V-U)'=\lambda U\ge0$. Consequently $0\le B\le V$. The stress identity uses only $V'=P$, so its bounds are unchanged.

## 2. A small active share suffices

Set $n_*=0.01$. In the [initial bound](initial_bound.md) the only use of temperature up to the lower estimate for $V'$ is to bound the thermal gain from above. The same envelope applies because $B\le V$. Thus for $0<n\le n_*$,
$$
 0.00060\,n^2<V(n)<0.00072\,n^2,\qquad P(n)>0.0012\,n .
$$
In particular $B'=\lambda(V-B)$ here. For $\lambda\ge l>0$ throughout this interval, scalar comparison and $e^{-x}\ge1-x$ give
$$
 B(n)\ge l\int_0^n e^{-l(n-u)}V(u)\,du
 >0.0002\,l(1-l\,n/4)n^3 \qquad (l\le60).
$$
At constant $\lambda=31$ this gives $B(n_*)>5.7195\times10^{-9}$. On the other hand $B(n)\le31\int_0^n V(u)\,du$, hence $B/V<0.4\cdot31n\le0.124$. More than **87.6%** of the visible energy is still inactive throughout this interval.

A different sufficient condition allows $\lambda=0$ until $n=0.008$. With $\lambda\ge200$ only required from 0.008 to 0.01, the same comparison and the increasing $V$ give
$$
 B(n_*)\ge V(0.008)(1-e^{-0.4})>0.00060(0.008)^2\frac{0.4}{1.4}>10^{-8}.
$$
Both examples therefore give $aT>0.00467$ at $n_*$ since $t_c>0.54$. Neither requires a positive rate after $n_*$.

For a fixed finite momentum cutoff and $\lambda$ continuous at zero, the [leading expansion](first.md) of total $V$ through cubic order still applies. All suppressed gain estimates use $B\le V$, and the same cold limits apply even if $B$ stays zero. With $V\sim Cn^2$, integration now gives $B=C\lambda(0)n^3/3+o(n^3)$. For $\lambda(0)>0$, the active temperature consequently starts as $n^{3/4}$ instead of the instantaneous prescription's $n^{1/2}$. The limit is for a fixed rate.

## 3. No temperature floor is needed at the start

A bound involving $1/T$ would fail during an interval with $B=0$. Use a different estimate through $n_*$. In one block the [absolute projected dissipative rate](warm.md) is at most $Gz\le G$. The coherent correction obeys $|H_{ij}|\le |R_{ij}|/2$ even in the cold limit, hence $\|H\|\le\|R\|_{\rm F}/2\le G/2$. The projected commutator costs at most $\|QHv\|\le G/2$ for the unit bright vector $v$ and $Q=I-vv^\dagger$. On tracked shells $y\ge1$ use $G<1.206\times10^{-6}$ and $q\ge20/a^2$. The integrated extra projected transfer, summed over three blocks, is at most
$$
 \frac{3(3/2)(1.206\times10^{-6})\,n_*}{20g(1-n_*)^2}<0.00543 .
$$
This fits in the 0.006 allowance of the [split proof](split.md) on either side of production. Rotation and free dispersion retain their separate bounds. This rate model has no additional Dirac connection term.

After $n_*$ the [cooling argument](cooling.md) applies directly to $B$, because $-B'\le(-P)_+$ and the positive inverse-power envelope used there bounds $(-P)_+$. We can sharpen that comparison by bounding the fall in comoving temperature directly.

Write $c=aT=t_c B^{1/4}$. During a putative fall from $c_1$ to $c_0>0$ use the interval between the last visit to $c_1$ and first subsequent visit to $c_0$. At each time, rescale the momentum integral in the inverse-power bound with $x=\kappa y/(2c)$. It becomes
$$
 (2c/\kappa)^3\int_0^\infty x^2\exp[-\sqrt{x^2+(a m_-/c)^2}]\,dx .
$$
For $c\le c_1$ this is at most $(c/c_1)^3$ times the integral with its prefactor evaluated at $c_1$. This factor cancels $c^3$ in $B'=4c^3 c'/t_c^4$. The same integrated upper bound $L(c_1)$ as in [the inverse-loss calculation](cooling.md) therefore gives
$$
 c_1-c_0\le t_c^4 L(c_1)/(4c_1^3).
$$
At $c_1=0.00467$ this inequality fails for both original lower levels $c_0=0.0041$ at spread at most $10^{-4}$ and $c_0=0.00375$ at spread at most $0.1$. Those falls are impossible. The two examples thus retain **all nine exclusions** of the original comparison. No optimality is asserted.

## 4. Slower conversion

Use the lower comparison above with $\lambda\ge l$ through $n_*$ only. In each row the two levels for $aT$ are given in millionths. Each of the last six entries is a scale factor through which 99% visibility is excluded at the stated mass spread.

| $l$ | Upper level | Lower level | $10^{-4}$ | $10^{-5}$ | $10^{-6}$ | $10^{-8}$ | $10^{-10}$ | $10^{-12}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 4670 | 4100 | 113 | 221 | 409 | 1648 | 11554 | 74175 |
| 1 | 1990 | 1930 | 108 | 206 | 373 | 1327 | 8611 | 54939 |
| 0.01 | 630 | 627 | 96 | 177 | 311 | 964 | 5528 | 35076 |
| 0.0001 | 199 | 198 | 80 | 143 | 248 | 715 | 3497 | 22131 |
| 0.0000001 | 35.4 | 35 | 55 | 98 | 170 | 485 | 1752 | 11069 |

Run **python3 -I -B delay.py** alongside the full study replay. It checks that the thermal energy reaches the upper level, verifies the inverse-loss barrier and checks the projected rate allowance through 16. For each endpoint and successor it compares rational tests with the separate high-precision calculation in [split_check.py](split_check.py). A smaller entry means a weaker guarantee. It does not establish faster heating. To determine the actual conversion rate one needs dynamics for the daughter particles, including their scattering, quantum statistics and formation times.

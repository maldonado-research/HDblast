# How far must a passive beam miss its target?

[Integer certificate](lower.py) · [Earlier two-age bound](https://github.com/maldonado-research/HDblast/blob/df6f1425ac68792769594f927b04c3d915fac0c8/research/HDBLAST_RADIATION_STORAGE_20261226/obstruction/obstruction.md)

Consider all emissions between source ages 0.52 and 0.80. Even allowing the two frequency classes to divide the angular profile however they like, a minimum error persists. The table gives **lower bounds** on the power-weighted mean angular total variation distance, in parts per million of emitted energy.

| Minimum lifetime $\tau$ | Wider A | Wider B |
|---:|---:|---:|
| 0.00010 | 5.23 | 10.24 |
| 0.00016 | 18.26 | 33.35 |

These bounds apply before imposing pressure, input power or entropy constraints. A receiver can average over angular errors. No bound on received flux follows here.

## Counting overlapping pairs once

Write $F_s$ for the target angular power measure and $Y_s$ for the actual output. Both have total $J(s)$ at each age. Write $e(s)=J(s)d_{\rm TV}(F_s/J(s),Y_s/J(s))$, with total variation distance defined as the supremum of absolute probability differences on sets. The table bounds $\int e(s)\,ds / \int J(s)\,ds$.

Each fixed-angle positive exponential reservoir with lifetime at least $\tau$ retains at least the fraction $\alpha=\exp(-h/\tau)$ of its output power in every angular set after a lag $h>0$. Adding branches preserves the inequality $Y_{t+h}(B)\ge\alpha Y_t(B)$. This includes equal output powers $J/2$ with lifetimes $\tau$ and $2\tau$. The proof also tolerates unequal branch powers and arbitrary initial angular inventories. It excludes angular conversion, coherent cancellation, sinks and prompt paths.

Choose test sets $B_t$, empty unless $t$ and $t+h$ are both in the study interval. Whenever $B_{s-h}$ and $B_s$ are both nonempty, require $B_{s-h}\subseteq B_s$. Then

$$
\int [\alpha F_t(B_t)-F_{t+h}(B_t)]\,dt
\le \int \left\langle \alpha 1_{B_s}-1_{B_{s-h}}, F_s-Y_s\right\rangle ds
\le \int e(s)\,ds.
$$

The first step subtracts the nonpositive expression for $Y$ and shifts the time variable. For the second, the angular test takes values among $0,\alpha-1,\alpha$ when the sets are nested and both active. If either set is empty its range still has length at most one. The signed difference $F_s-Y_s$ has zero mass, so a test of range at most one costs at most $e(s)$. Integrating a separate triangle inequality for every pair would instead cost up to $(1+\alpha)\int e(s)\,ds$.

## A moving angular cutoff

The target pushes uniform $u\in[0,1]$ to $q=\ell+fG(u)$ where

$$
G(u)=u+\frac{u^{1/3}+1-(1-u)^{1/3}}{8},\qquad
\ell=10^{-8}+[a(2-a)]^{3/2}.
$$

Use an advance $z=\tau$ in addition to the test lag $h$. Take $h=0.00016$ for $\tau=0.00010$ and $h=0.00026$ for $\tau=0.00016$. For a receding lower edge let $L=\ell$ and use the set $q<L(t+h+z)$. For a receding upper edge reflect the coordinate to $-q$, take $L=-\ell-5f/4$ and use $-q<L(t+h+z)$. The same $G$ works by symmetry. Require $L'>0$ throughout $[t,t+h+z]$ in either case. Since $f'>0$, both edges cannot recede at once. The two tests starting at $s-h$ and $s$ overlap in their velocity checks, so they must use the same edge whenever both are active. Their cutoffs are ordered as required. The future cutoff only defines a mathematical test on a prescribed target.

With $H=G^{-1}$ extended by 0 and 1 outside the band, the contribution per unit starting time is

$$
 \alpha J(t)H\left(\frac{L(t+h+z)-L(t)}{f(t)}\right)
 -J(t+h)H\left(\frac{L(t+h+z)-L(t+h)}{f(t+h)}\right).
$$

Take empty sets whenever a positive contribution cannot be certified. This preserves the nesting condition.

## Enclosure of the profiles

Run **python3 -IB lower.py** with assertions enabled. The arithmetic uses integer intervals in units of $10^{-18}$. The grid spacing is $1/50000$. The calculation covers whole cells, including the times between grid points.

* The [source law](https://github.com/maldonado-research/HDblast/blob/df6f1425ac68792769594f927b04c3d915fac0c8/research/HDBLAST_CAUSAL_STEERING_20261226/source.md) gives $J=\Sigma(g-8\Sigma)$, $f=1.01J/[800(\Sigma/0.10278215)^{5/2}]$ and $f'=f(3g/2-4\Sigma)$. The script evaluates these over each cell using the closed form of $\Sigma$. The denominator is $\Sigma(0.52)-\Sigma(0.80)$.
* At each cell center the [two delayed copies](https://github.com/maldonado-research/HDblast/blob/df6f1425ac68792769594f927b04c3d915fac0c8/research/HDBLAST_CAUSAL_STEERING_20261226/phase.md) use the exact exponential response with relaxation time 0.005. For a cosine starting at zero elapsed time the response at $t$ is $(\cos \omega t+k\sin \omega t-e^{-t/0.005})/(1+k^2)$ with $k=0.005\omega$. The previous segment contributes its decaying endpoint. Each ramp has shape $(3\pm4\cos x+\cos 2x)/8$, with $x$ running from 0 to $\pi$ over at least 0.062. Differentiating gives absolute bounds $3/4$ and $1$ in $x$ for the first and second derivatives. First derivatives match at every join. Convolution with the unit-mass positive kernel preserves these bounds after scaling. Thus $|a'|<0.165$ and $|a''|<11$ for total amplitude 0.004. Multiplying those limits by half a cell width encloses $a$ and $a'$ throughout the cell.
* The script uses $3.141592653589793238<\pi<3.141592653589793239$. Angles are divided by eight and exponent arguments by 32. Taylor expansions on $[0,1]$ through degrees 19 and 20 respectively have remainders below one arithmetic unit, using $1/20!$ and $2/21!$. The code then doubles angles or squares exponentials. Integer square roots give directed enclosures.
* A displacement across an integer number of cells from a fractional starting position has a lower bound given by the smaller of two adjacent full-cell sums of lower speeds, multiplied by the cell width. The fractional position interpolates the two sums. Use the larger adjacent sum of upper speeds for the upper bound. For the cap probabilities, bisect $x=u^{1/3}$ on a grid of spacing $10^{-6}$ using $G(x^3)\le y$ exactly when $(1+x+8x^3-8y)^3\le1-x^3$. The two reported decimals are rounded down.

## A translating example where the test is sharp in the long-time limit

This separate example has **one branch** and a coordinate on the real line. Write $x=q-s/\tau$. Let the target density, before normalization, be zero for $x<0$, equal to $x^2$ on $[0,3]$ and equal to $9e^{3-x}$ for $x>3$. The tail makes its total finite, equal to 18. Replace the entire part $x<3$ by $9e^{x-3}$ to obtain an output of the same mass. Its required incident density is $Y-\partial_xY$, zero below 3 and $2Y$ above 3. Initial inventory is allowed.

Let $b\in(0,2)$ solve $9e^{b-3}=b^2$. The ratio $9e^{x-3}/x^2$ decreases on $(0,2)$ then increases to one at 3, so the output exceeds the target only below $b$. Its distance after normalization is $(b^2-b^3/3)/18$. Use $B_t=\{q<t/\tau+3\}$ and $h=(3-b)\tau$. Each time pair gives exactly this distance since $9\alpha=b^2$. On a duration $D>h$, the mean lower bound is $(1-h/D)$ times the achieved distance. The gap vanishes as $D\to\infty$. The example explains the scale of the test lags. It leaves optimality for the finite HDblast beams open.

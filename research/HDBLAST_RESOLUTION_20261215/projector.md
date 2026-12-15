# From a quantum source to an outgoing energy spectrum

[Study guide](README.md) · [Solver](projector.py) · [23 threshold comparisons](projection.csv) · [The two input states](../HDBLAST_TIMING_20261215/README.md)

The two inputs convert with the same probability, about 65.22 times per billion incident parents. **The energy distributions of those conversions differ.** For example, at a threshold of 1.188 the upper tail contains about 24.94% of conversions from Source + and 24.43% from Source −. At 1.374 the ordering reverses.

Here $S=\sigma/d$ measures the pair energy **above** the fixed momentum scale $P$ in units of the gap $d=\Omega-P$. A pair has energy $P+dS$. Its gain over the parent energy $\Omega$ is $d(S-1)$. A threshold $s$ accepts $S>s$.

| $s$ | Source + fraction | Source − fraction | Ratio + / − |
|---:|---:|---:|---:|
| 1.0000 | 0.579880 | 0.580552 | 0.9988 |
| 1.1880 | 0.249408 | 0.244261 | 1.0211 |
| 1.3740 | 0.097023 | 0.100845 | 0.9621 |
| 1.6000 | 0.018152 | 0.017216 | 1.0544 |
| 1.7935 | 0.000036753 | 0.000047435 | 0.7748 |

The final row has a stronger relative contrast but very few accepted events. Its probabilities per incident parent are about $2.40\times10^{-12}$ and $3.09\times10^{-12}$. The two intermediate thresholds 1.188 and 1.374 are exploratory choices from scans of absolute and standardized differences. The calculation assumes ideal access to the true final pair energy. Predicting the probability that an instrument accepts a conversion requires its response as well.

## 1. Parent wave including repeated transitions

Keep the [fixed static Hamiltonian](../HDBLAST_WORK_20261215/clock.md) and the [timing study preparations](../HDBLAST_TIMING_20261215/README.md). In gap units the mass of the auxiliary coordinate is $m=0.84$, the interaction length is $q=dL=8$ and the cutoff is 4. Take $v=P/\Omega=\sqrt{0.9996}$ and $\eta=10^{-8}$. Write $y=K/d=0.42+h x$, with $h=0.415$, $-1\le x\le1$, $\tau=\sqrt y$, $D=1+y$ and incident speed $u=\sqrt{2/m}\,\tau$. The auxiliary coordinate carries kinetic energy. Its speed has no relativistic interpretation.

Use $r=Q/L$ for position in the interaction region and $f(r)=\sin^2(\pi r)$ there. In the integral equation below, consecutive kernels denote composition with integration over $0\le r\le1$, and $f$ denotes multiplication. Let $a=|r-r'|$, $U=\sqrt{2D/m}$ and $W=\sqrt{2(4-D)/m}$. The parent wave satisfies

$$
 \psi_\tau=e^{iqmur}-\frac{q^2}{u}\,G f B f\psi_\tau,\qquad
 G(r,r')=e^{iqmu a}.
$$

The loop kernel is

$$
 B(r,r')=\frac{\eta m}{2\pi}\left[
 \int_0^U (D+v-mw^2/2)e^{iqmw a}\,dw
 -i\int_0^W (D+v+mw^2/2)e^{-qmw a}\,dw
 \right].
$$

To derive it, solve each pair channel with its outgoing Green function. A propagating channel contributes $-i e^{iqmw a}/w$, an evanescent channel $-e^{-qmw a}/w$. In both cases the spectral Jacobian $|dS|=mw\,dw$ cancels the denominator. The parent propagator contributes $-iG/u$. This includes virtual excursions into the closed channels while only open channels contribute outgoing flux. The cutoff and all bare couplings remain fixed.

The program evaluates the two speed integrals analytically, with a Taylor expansion at small arguments. It samples the spatial region at Gauss nodes, splits the integral at each kernel cusp $r=r'$ and integrates the interpolated input on each subinterval. A linear solve includes repeated transitions in this discretization.

## 2. Outgoing flux and input matching

Let $z$ be the **signed** outgoing clock momentum divided by $d\sqrt{2m}$. Energy conservation gives $S=D-z^2$. For $|z|\le\sqrt D$, define

$$
 I_\tau(z)=\int_0^1 f(r)\psi_\tau(r)e^{-iq\sqrt{2m}\,zr}\,dr,\qquad
 F_\tau(z)=(D-z^2+v)|I_\tau(z)|^2 .
$$

Multiplying the squared outgoing amplitude by the outgoing-to-incident speed ratio and changing variables from $S$ to $z$ gives

$$
 \frac{1}{\eta}\frac{dN}{dz}=\frac{m q^2}{2\pi\tau}F_\tau(z).
$$

Both directions are included. The code tests that the two elastic probabilities and the integrated conversion probability sum to one. The Born limit uses the incoming plane wave in $I_\tau$.

At fixed $x$ the integrals against 1 and $S-1$ give $n=N/\eta$ and $t=\Delta/(\eta d)$ respectively. Write $\langle g\rangle=\int_{-1}^1(1-x^2)^2g(x)\,dx$, $h_3=x^3-x/3$ and $h_5=x^5-5x/33$. Recompute the preparations from those integrals,

$$
 A=-\frac{\langle t\rangle}{\langle x^2t\rangle},
 \qquad C=\frac{\langle n h_3\rangle}{\langle n h_5\rangle},\qquad
 p_\pm(x)=\frac{(1-x^2)^2[1+A x^2\pm20(h_3-C h_5)]}{16/15+16A/105}.
$$

The program obtains $A\simeq28.30675109$ and $C\simeq1.164459129$. The exact ratios specify the inputs. Distinct incoming energies are orthogonal for these asymptotic energy measurements. Averaging uses $p_\pm(x)\,dx$ once, with the incident flux normalization already included. Since $dx=2\tau\,d\tau/h$, the packet conversion probabilities are

$$
 N_\pm=C_0\int_{\tau_0}^{\tau_1} p_\pm(x)
       \int_{-\sqrt D}^{\sqrt D}F_\tau(z)\,dz\,d\tau,\qquad
 C_0=\frac{\eta m q^2}{\pi h},\qquad
 (\tau_0,\tau_1)=(\sqrt{0.005},\sqrt{0.835}).
$$

## 3. Direct tails and continuous densities

For $0\le s<1.835$, keep $\tau$ in the incident range with $D\ge s$. Set $b=\sqrt{D-s}$ and $\lambda=\ln(\tau+b)$. Then

$$
 d\tau=b\,d\lambda,\qquad
 \tau=\tfrac12(e^\lambda+(s-1)e^{-\lambda}),\qquad
 b=\tfrac12(e^\lambda-(s-1)e^{-\lambda}).
$$

The transform integrates smoothly even where the accepted interval shrinks to zero. Put $z=b\xi$. The conditional tail becomes

$$
 T_\pm(s)=\frac{C_0}{N_\pm}\int p_\pm(x)b^2
          \int_{-1}^1 F_\tau(b\xi)\,d\xi\,d\lambda .
$$

For the conditional density, evaluate the two roots $z=\pm b$ at the specified energy. The change in $d\tau$ cancels the factor $1/b$ in the Jacobian, giving

$$
 g_\pm(s)=\frac{C_0}{2N_\pm}\int p_\pm(x)
             [F_\tau(b)+F_\tau(-b)]\,d\lambda .
$$

Both formulas use barycentric polynomial interpolation of the spatial solution in $\tau$. Each tail is evaluated directly over the allowed region. For a second check the program integrates the densities independently over intervals split at the thresholds and at $S=1.005$, where the lowest accessible incident energy begins to rise. The quadrature uses square-root coordinates at the two kinematic endpoints 1.005 and 1.835. No fitted spectrum or histogram enters these probabilities.

## 4. Checks and use

Run **python3 -I -B projector.py** from this directory with NumPy and SciPy. Add **--write** to refresh [projection.csv](projection.csv). The script compares 28 and 36 spatial nodes with 36 and 48 nodes per spectral integral respectively. The largest change across the listed tail probabilities was below $2\times10^{-13}$ in the reference run. The checks also cover density normalization, agreement between the two tail integrals, several Fourier moments and the independent [coupled-channel calculation](../HDBLAST_TIMING_20261215/scattering.py) of the packet parameters, total conversion probability and mean shifts. Refinement differences are numerical tests. They cannot establish accuracy in a different physical model.

In the table **s** is the cut, **plus** and **minus** are conditional probabilities, **minus_plus** subtracts the plus column from the minus column and **ratio** divides plus by minus. The last two columns multiply the conditional tails by their respective total conversion probabilities.

For additional responses, import the module in a Python session whose module path includes the study directory.

~~~python
import numpy as np
from projector import build

model = build()
print(model.rate)                      # conversion per incident parent
print(model.tail(1.42))                # conditional tail
print(model.density([1.2, 1.42]))      # rows are Source + and Source −
moments = model.average(lambda s: np.column_stack([s - 1, (s - 1)**2]))
nodes, weights = model.rule(edges=[1.42])
print(weights[:, nodes > 1.42].sum(axis=1))
~~~

Supply a vectorized function with its first axis indexing $S$. For jumps, pass each cut in **edges** or call **tail**. For narrow or rapidly oscillating responses, refine the rule and check convergence separately. Fractions concern the stated pair of preparations. A single count above a threshold does not determine the mean transfer for an arbitrary source.

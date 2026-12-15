# Which energy bins separate the two matched packets?

[Study guide](README.md) · [Packet construction](../HDBLAST_TIMING_20261215/README.md) · [Earlier interval certificate](../HDBLAST_TIMING_20261215/certificate.py) · [Calculation](bins.py) · [Enclosures](bins.csv)

**The source that supplies energy on average has fewer conversions above the parent energy.** For the matched packets the direction of the difference in upper-tail counts reverses several times as the threshold rises. At least four thresholds give identical counts. Combining three intervals separates the conditional probabilities by more than 1.22 percentage points. Even with an arbitrary bounded error in the assigned energy, a smaller separation survives.

## What to count

Retain the earlier fixed Hamiltonian, $\eta=10^{-8}$, and the two exact preparations. The pair energy is $\Omega+d(S-1)$ with $S=\sigma/d$. For a set $B$, let $p_\pm(B)$ be the probabilities of $S\in B$ **among conversions**. Write $F(s)=p_-(S>s)-p_+(S>s)$. The bounds include further conversions after the first Born term.

| Threshold $s$ | Bounds on $10^6 F(s)$ |
|---:|---:|
| 1 | 670.58 to 673.36 |
| 1.188 | −5151.37 to −5141.68 |
| 1.374 | 3817.85 to 3825.43 |
| 1.42 | 2635.97 to 2641.26 |
| 1.50 | −456.76 to −455.88 |
| 1.60 | −937.24 to −935.31 |
| 1.70 | 36.03 to 36.35 |
| 1.7935 | 10.67 to 10.70 |

The CSV encloses opposite signs at the endpoints of each of

$$
 (1.100,1.101),\quad (1.2785,1.2795),\quad
 (1.4845,1.4855),\quad (1.6905,1.6915).
$$

The outgoing signed momentum has an integrable continuum density. At any fixed incident energy the preimage of a single $S$ contains at most two momenta, so there is no atom. Thus $F$ is continuous and vanishes somewhere inside each listed interval. This proves existence without asserting uniqueness. Counting only above one such threshold cannot identify these inputs.

At $s=1.7935$ the plus and minus **per incident parent** probabilities lie in $(2.3962,2.3978)\times10^{-12}$ and $(3.0935,3.0942)\times10^{-12}$ respectively. Their ratio lies between 0.77449 and 0.77502. A simple cross-check works throughout $1.7935\le s<1.835$. Energy conservation forces the initial coordinate $x>0.9$. With $z=x^2$, $H(x)/x=z-Cz^2+5C/33-1/3$ decreases in both $z$ and $C$ there, and is below $-0.1$ at $z=0.81,C=1.1644$. Hence $20H<-1.8$ and $1+Ax^2<29.33$. The ratio of incident densities is below $27.53/31.13<0.885$. Any nonnegative common response supported there preserves the inequality after integration. Both yields in this tail are positive. The parent correction bound below keeps the wave nonzero inside the interaction. Its product with the spatial profile is compactly supported and nonzero, so the Fourier transform cannot vanish on the whole open interval of accepted final momenta.

## A union of three intervals

An exploratory Born scan suggested the following cut points. The calculation encloses this specific choice and makes no optimality claim.

$$
 B=(1.055,1.188]\ \cup\ (1.366,1.557]\ \cup\ (1.728,\infty).
$$

The interval results give

$$
 0.3095982<p_+(B)<0.3096190,\qquad
 0.3218496<p_-(B)<0.3218580,
$$

$$
 0.0122347<p_-(B)-p_+(B)<0.0122557.
$$

This also lower-bounds the total variation distance between the two conditional energy laws. The signed difference is enclosed directly, retaining the common normalization.

**Bounded errors.** Suppose every conversion is retained and the recorded value obeys $|S_{\rm obs}-S|\le0.001$, about 0.20002 parts per million of $\Omega$ in energy units. The error may depend on the input and on $S$. Widening each interval by 0.001 at each finite edge includes every true value that could be accepted. Narrowing it by that much retains only values guaranteed acceptance. Evaluating the widened set for plus and the narrowed set for minus yields

$$
 p_+^{\rm obs}(B)<0.31372585,\qquad
 p_-^{\rm obs}(B)>0.31772953.
$$

The contrast exceeds 0.00400368. If the error bound can fail on a fraction at most $\beta$ of conversions in each input, subtract $2\beta$ from this guarantee. These are theoretical conditions on the readout. They do not account for missed conversions, backgrounds or uncertainty in the Hamiltonian.

## How the bounds are obtained

Use $y=r+hx$, $r=0.42$, $h=0.415$, $D=1+y$, $m=0.84$, $q=8$, $v=\sqrt{0.9996}$ and $u=\sqrt{2y/m}$. For $E=D-s>0$ normalize the signed outgoing momentum to its allowed range in this tail. With $-1<z<1$ this gives $S=D-Ez^2$ and $\xi=q\sqrt{2m}(\sqrt y-z\sqrt E)$. The monochromatic Born count divided by $\eta$ is

$$
 n_{1,s}(x)=\frac{m q^2}{2\pi}\sqrt{\frac E y}
 \int_{-1}^1 (S+v) W(\xi)^2\,dz,\qquad
 W(\xi)=\int_0^1\sin^2(\pi t)\cos(\xi(t-1/2))\,dt.
$$

It vanishes for $E\le0$. The [earlier bound](../HDBLAST_TIMING_20261215/README.md) gives the parent correction in sup norm as $b/(1-b)$ where

$$
 b=\frac{\eta q^2}{4u}(Y+R),\qquad
 Y=\frac{\sqrt{2mD}}{2\pi}(2D/3+v),\quad
 R=\frac{\sqrt{2m(4-D)}}{2\pi}[D+v+(4-D)/3].
$$

The propagator retains **all** open and closed channels. Only the outgoing projection is restricted. Since the profile integral is $1/2$, the squared overlap changes by at most $[(1-b)^{-2}-1]/4$. Integrating over the tail gives

$$
 |n_s-n_{1,s}|\le \frac{q^2}{2}
 \frac{m}{2\pi}\sqrt{\frac E y}(D+v-E/3)
 [(1-b)^{-2}-1].
$$

The program bounds $b<2\times10^{-5}$ and integrates this error on 256 interval cells in the supported $x$ range with the absolute even and odd weights.

Use the prior enclosures $28.28<A<28.33$, $1.1644<C<1.1646$ and its polynomials $H=h_3-C h_5$. For $w=(1-x^2)^2$, $Z=\int w(1+Ax^2)dx$, the per-incident count divided by $\eta$ is $\int w(1+Ax^2\pm20H)n_s dx/Z$. The conditional denominator before dividing by $Z$ is the common even integral $\int w(1+Ax^2)n_0 dx$, since $\int w H n_0 dx=0$ for the exact pair. Recompute this integral at $s=0$. Retaining the same $A$ in numerator and denominator gives fractional linear functions of $A$ at fixed $C$ with positive denominators. Enclosing both endpoints therefore suffices. For $B$ combine the Born integrals with alternating signs and add all error radii before division. The signed columns give the count for source $-$ less that for source $+$. The CSV reports **difference_ppm** per million conversions.

### Quadrature and replay

Run the earlier certificate and then **python3 -I -B bins.py** here with mpmath 1.3.0. Add **--write** to regenerate the CSV. The script checks 64 disjoint Legendre root brackets by polynomial sign changes and encloses their weights, using 90 decimal digits of interval arithmetic. At the nodes it uses $W(\xi)=\sin a/[2a(1-(a/\pi)^2)]$, $a=\xi/2$, checking each denominator excludes zero. The integral representation controls complex continuation.

For $s=0,1$ use the earlier affine map to $\sqrt y$ so the Jacobian cancels $1/\sqrt y$. For $s>1$, set $\alpha=(1+t)/2$, $E=(1.835-s)\alpha^2$, $y=s-1+E$. Then $dx/dt=(1.835-s)\alpha/h$ and $\sqrt E$ continues linearly. Split the $\alpha$ interval at $1/2$ for cuts below 1.08 in this branch.

On the two Bernstein ellipses of parameter 2 each standardized coordinate has modulus at most 1.25 and imaginary part at most 0.75. On an unsplit panel $\operatorname{Re}\alpha^2\ge(1-9/16-25/34)/4>-0.075$ by minimizing on the ellipse. Here $s\ge1.100$. On split panels $s\ge1.054$ and $|\operatorname{Im}\alpha|\le0.1875$. Both give $\operatorname{Re}y>0.02$. In the $s=0$ map $\operatorname{Re}D>0.89$. Over all maps $|\sqrt y|<1.03$, $|\sqrt E|<1.44$, $|x|<3.6$, $|\xi|<30$, $|S+v|<6.4$, and the Jacobian times $\sqrt{E/y}$ after cancellation has modulus below 16. The four polynomial factors $w(1,x^2,h_3,h_5)$ have modulus below $1.3\times10^5$ each. With $|W|^2\le e^{30}/4$ the transformed integrands are bounded by $e^{50}$. The Chebyshev tail after degree 127 has norm at most $4e^{50}2^{-128}$. The positive Gauss rule and integration each have norm 2 and agree on that polynomial truncation. Applying the one-coordinate error in turn in the two coordinates gives a tensor error at most $64e^{50}2^{-128}<10^{-15}$ per panel and moment. The code adds it before division and checks the printed enclosures against the resulting intervals.

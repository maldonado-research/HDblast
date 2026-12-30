# How much power leaves near the fastest direction?

[Study](README.md) · [Interacting directions](evolution.md) · [Probe calculation](opening.py) · [Results](opening.csv) · [Earlier ray equations](../HDBLAST_BACKSCATTER_20261230/front.md)

**Three mixtures have the same mean inward speed 0.80 and the same earliest arrival at age 0.30299. Their first cumulative signals rise as the second, two-and-a-half and third powers of time since arrival.** For a known launch and a regular front, this rise measures the concentration of reflected energy near the fastest occupied direction. The test uses integrated energy at the emitter. No pairing of individual particles to departures is needed.

## Which information is recoverable?

Let $v$ label the outward light cone at departure from the receiver. Let $\mu_*$ be the supremum of the occupied inward normal speeds in the receiver frame and $d=\mu_*-\mu$. Use a fixed positive measure of **crossing energy**, with cumulative fraction $F(d)$ of the incident energy sent back at speeds in $[\mu_*-d,\mu_*]$. Thus $F(0)$ is the fraction on the leading cone and $F(\mu_*)\le 1$. The distribution can have discrete and continuous parts.

Let $T(v,d)$ be the age of direct first impact at the emitter and $E(v,d)$ the impact energy per unit receiver departure energy. Assume the following.

* The incident energy per solid angle in $dv$ is $L(v)\,dv/C(v)$, with $C=d\tau/dv\to C_0>0$ and $L(v)\sim L_N v^N$, $L_N>0$, $N$ a nonnegative integer.
* Near $(0,0)$ the impacts are transverse, $E\to E_*>0$, and $T$ has continuous one-sided first derivatives. Write $T_*=T(0,0)$, $S=T_v(0,0)>0$ and $\beta=T_d(0,0)>0$. Use limits for an unoccupied endpoint.
* Only that neighborhood contributes as the deadline decreases to $T_*$. There are no earlier branches, competing later departures or additional returns in the measurement.

The cumulative energy **back at the emitter** up to age $T_*+t$ is
$$
 A(t)=\iint_{T(v,d)\le T_*+t}\frac{L(v)E(v,d)}{C(v)}\,dv\,dF(d).
$$
For $p=N+1$ and $K=L_N E_* /(p C_0 S^p)$ the following holds in both directions for $M>0$, $\alpha\ge 0$,
$$
 \boxed{
 F(d)\sim M d^\alpha
 \quad\Longleftrightarrow\quad
 A(t)\sim K M\,\beta^{-\alpha}
 \frac{p!}{\prod_{j=1}^p(\alpha+j)}\, t^{p+\alpha}.}
$$

In particular $\lim_{t\downarrow0} A(t)/(K t^p)=F(0)$, including when the limit is zero. A continuous law with nonzero speed density at its upper edge adds one power. With a radial upper edge and diffuse intensity in four spatial dimensions the cumulative fraction for full reflection is $(2d-d^2)^{3/2}$. It adds $3/2$ powers, recovering the [earlier diffuse result](../HDBLAST_BACKSCATTER_20261230/front.md) after integration in time. The exponent also depends on the source. A quadratic launch adds one further power compared with the linear first segment of [this table](launch.csv).

## Proof and finite windows

Use the exact directional delay $x(d)=T(0,d)-T_*$ and $G(x)=F(d(x))$ near zero. Then $x(d)\sim\beta d$. For $x<t$, the last accepted label is $(t-x)/S$ times a factor tending uniformly to one by continuity of $T_v$. Integrating in $v$ yields
$$
 A(t)\sim K H(t),\qquad
 H(t)=\int_{[0,t]}(t-x)^p\,dG(x)
 =p\int_0^t(t-x)^{p-1}G(x)\,dx .
$$
The latter identity counts an atom at zero. It exhibits $H/p!$ as the $p$-fold integral of $G$ from zero. Successive integrations give the forward formula. The atom limit also follows directly by bounding $H/t^p$ between $G(0)$ and $G(t)$.

For the converse, if $J(t)=\int_0^t g(s)\,ds\sim D t^b$ for nondecreasing $g$ and $b>0$, bracket $g(t)$ by the backward and forward secants of $J$ over lengths $\epsilon t$. Dividing by $D t^{b-1}$, taking $t\downarrow0$ and then $\epsilon\downarrow0$ gives $g(t)\sim b D t^{b-1}$. All successive integrals of $G$ are nondecreasing. Applying this argument $p$ times recovers $G$ and hence $F$. This step avoids assuming an angular density or differentiating a measured asymptotic expansion.

For a finite observation, suppose independent bounds over the contributing region give $s_-\le T_v\le s_+$ and $b_-\le L E/(C v^N)\le b_+$, all positive. Put $K_-=b_-/(p s_+^p)$ and $K_+=b_+/(p s_-^p)$. Then $K_-H\le A\le K_+H$. For any $0<t<t'$ within this region,
$$
 \frac{A(t)}{K_+t^p}
 \le F(d(t))\le
 \frac{A(t')}{K_-(t'-t)^p}.
$$
The later measurement counts all directions with delay at most $t$ with weight at least $(t'-t)^p$ in $H(t')$. Lower and upper measurement bounds can replace the two numerators respectively. Use the actual inverse delay $d(t)$ for this test. Leading slopes alone supply no certified finite-window errors.

## Direct probes of the absorbing solution

Send an infinitesimal sample from the first $0.0000625$ of departure labels. Quote energy per unit reflected fraction, so $F$ is normalized to one in these examples. The three laws with $\mu_*=0.85$ are equal atoms at 0.75 and 0.85, a cumulative law $F(d)=\sqrt{d/0.15}$ up to $d=0.15$, and a uniform speed on $[0.75,0.85]$. All have mean deficit 0.05. They give the same reflected normal pressure per unit incident power. The diffuse check has a different mean and a radial upper edge.

| Distribution | Predicted exponent | Measured exponent | $A(0.000025)$ |
|---|---:|---:|---:|
| Two atoms | 2 | 2.00008 | 7.17077 × 10⁻¹⁴ |
| Square root | 2.5 | 2.50006 | 1.18856 × 10⁻¹⁵ |
| Uniform | 3 | 3.00003 | 1.73147 × 10⁻¹⁷ |
| Diffuse | 3.5 | 3.49991 | 4.11001 × 10⁻²⁰ |

The measured exponent is $\log_2[A(2t)/A(t)]$ at $t=0.000025$. For the first three cases $(T_*,S,\beta)\simeq(0.30298997,4.61991037,0.69021243)$. For the diffuse case it is $(0.22245062,4.32154382,0.40755935)$. The very small energies illustrate the practical cost of resolving this limit.

Run **python3 -IB opening.py** with the [previous study](../HDBLAST_BACKSCATTER_20261230/front.py) in the adjacent directory. Supply a new output filename to generate the table. The code uses that study's background and first ray. For the angular derivative it evolves $z=1/r$, $l=\lambda^2$, $Z=z_d$, $W=l_d$ in Vaidya time $U$. Writing $J=z-2mz^3$, the variations satisfy
$$
 \frac{dZ}{dU}=JZ-W/2,\qquad
 \frac{dW}{dU}=2JW+2(1-6mz^2)lZ .
$$
Initially $Z=0$ and $W=2(\sigma_0+k_0)^2/(1+\mu_*)^2$. The hit condition gives $\beta=-2Z/[a((z/a)^2-l)]$ evaluated at impact. The sign is positive since $1-6mz^2<0$ throughout the control gap, keeping $W>0$ and $Z<0$ after launch.

Separately the code propagates probes from nonzero labels, solves the nonlinear deadline equations for the speed and label cutoffs, and integrates their shifted energies by Gauss–Legendre quadrature in $\sqrt{d/d_{\max}}$ and the scaled departure label. The largest deadline offset is 0.0002. The active labels end before the probe cutoff. Increasing from one to two Runge–Kutta steps per input interval and from five to six nodes in each quadrature changes the measured-to-leading energy ratios by less than $2\times10^{-9}$. This is a refinement check, with no rigorous error enclosure.

The inverse formula applies to a gravitating mixture only when its own front satisfies the hypotheses with known coefficients. The probe numbers use the absorbing metric throughout. A moving angular distribution, a different launch power or overlapping first-hit branches could change the inferred exponent. Even an exact onset law leaves the distribution far from the leading direction undetermined.

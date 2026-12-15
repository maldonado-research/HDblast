# Which source recoils distinguish the two preparations?

[Study guide](README.md) · [Matched timing packets](../HDBLAST_TIMING_20261215/README.md) · [Calculation](recoil.py) · [Numerical results](recoil.csv)

**Measuring every outgoing source and selecting only conversions answer different questions.** For these two specified quantum states a majority vote on 529 independent outgoing sources suffices to identify the input with less than 5% error. Almost all these sources leave the parent intact. Among actual conversions a single high-momentum cut gives a second test with less than 4.9% error using 2.7 million conversions. Both bounds hold for either label in the fixed model. They transfer to a sign decision only because the [timing study](../HDBLAST_TIMING_20261215/README.md) establishes opposite mean transfers for these two preparations.

## 1. A vote using all incident trials

Keep the same incoming band $a=0.005\le y=K_{\rm in}/d\le b=0.835$, $r=0.42$, $h=0.415$, $x=(y-r)/h$, mass $M=md$ with $m=0.84$, and gap $d=\Omega-P$. Define signed outgoing momentum $w=p_{\rm out}/(d\sqrt{2m})$. Then $w^2=K_{\rm out}/d$. Elastic reflection reverses the sign but preserves $w^2=y$. The source densities in $dx$ are

$$
 p_\pm(x)=\frac{(1-x^2)^2}{Z}[1+Ax^2\pm20H(x)],\quad
 H=x^3-x/3-C(x^5-5x/33),\qquad Z=\frac{16}{15}(1+A/7).
$$

For every trial compute $x'=(w^2-r)/h$. Vote for $+$ if

$$
 x'<-0.81\quad\text{or}\quad -0.45<x'<0\quad\text{or}\quad 0.45<x'<0.81 .
$$

Otherwise vote for $-$. These boundaries approximate the sign changes of $H$. Use the majority of independent preparations of one fixed unknown label. Assume every outgoing source is available. Allow an absolute instrument error at most $\epsilon$ in $x'$, a hard bound distinct from Gaussian noise.

| $\epsilon$ | Correct vote probability exceeds | Trials | Error at most |
|---:|---:|---:|---:|
| 0 | 0.5358 | 529 | 0.04951 |
| 0.005 | 0.5225 | 1,351 | 0.04895 |

For $+$ integrate $p_+$ over the three voting intervals after moving each decision edge inward by $\epsilon$ and intersecting with $[-1,1]$. Reflection gives the same result for $-$. The resulting probability has an affine numerator and positive affine denominator $Z$. Its minimum on the [certified rectangle](../HDBLAST_TIMING_20261215/certificate.py) $28.28\le A\le28.33$, $1.1644\le C\le1.1646$ occurs at a corner. Subtract $6.53\times10^{-8}$ to allow every conversion to spoil a vote. The script integrates the polynomials and sums the binomial lower tails at the displayed probability floors using rational arithmetic. These are bounds for observing the source spectrum. They require no conversion tag.

## 2. What a converted source carries

Use the same stationary scattering model, $q=dL=8$, $v=\sqrt{0.9996}$, $\eta=10^{-8}$ and cutoff $\sigma/d=4$. The dimensionless pair energy above $P$ is $S=\sigma/d=1+y-w^2$. Let

$$
 W(\xi)=\int_0^1\sin^2(\pi z)\cos[\xi(z-1/2)]\,dz,\qquad
 \xi=q\sqrt{2m}(\sqrt y-w).
$$

Changing variables in the signed outgoing spectrum of the timing study gives the first Born density per incident energy

$$
 k(w,y)=\frac{1}{\eta}\frac{dN_1(y)}{dw}
 =\frac{mq^2}{2\pi\sqrt y}(1+y-w^2+v)W(\xi)^2,\qquad |w|\le\sqrt{1+y}.
$$

It vanishes elsewhere. For each label integrate against $p_\pm(x)dx$ and divide by the corresponding integrated count. The following are first Born means **among conversions**, with $A,C$ recomputed by the timing construction at this order.

| Mean | $+$ | $-$ |
|---|---:|---:|
| Incoming $y$ | 0.33949506 | 0.33940093 |
| Outgoing $w$ | 0.46574511 | 0.46575585 |
| Outgoing $w^2$ | 0.33947813 | 0.33941786 |
| Transfer $y-w^2$ | +0.00001693 | −0.00001693 |

Subtracting the outgoing kinetic energy from the **unconditional** incoming mean 0.42 would infer positive transfer for both labels. The converter population is selected by an energy-dependent transition probability. Even the larger mean outgoing kinetic energy for $+$ is consistent with the pairs gaining energy.

## 3. A single threshold with controlled error

Among **2,700,000 independent tagged conversions**, choose $+$ if at least **10,791** have $w>1.241$, otherwise choose $-$. Assume ideal signed momentum resolution and unbiased event selection. The expected number of incident trials is about $4.1\times10^{13}$. This model assumes access to a source degree of freedom whose cosmological observability has yet to be established.

Write $p_\pm^{>}=e\pm o$ for the true conditional probabilities of crossing the cut. The interval calculation gives

$$
 0.0039860<e<0.0040081,\qquad
 0.00007573<o<0.00007677,\qquad
 p_+^{>}>0.004061,\quad p_-^{>}<0.003933 .
$$

The two error probabilities increase as the success probabilities approach the last two respective bounds. The code evaluates the binomial tails at those bounds, normalizing weights from the mode out to 1,000 steps on each side. The outward probability ratios decrease, so the next ratio bounds each omitted tail by a geometric series. Counting both omitted tails against the decision and omitting them from the normalizer gives errors below 0.04748 and 0.04809. The squared Hellinger distance of the two binary laws also satisfies $1-B\ge o^2/[2e(1-e)]>7.18\times10^{-7}$ by rationalizing the two square roots in the affinity $B$.

**Interval check.** Set $c=1.241$, $s=\sqrt y$ and integrate the kernel over $\sqrt{c^2-1}<s<\sqrt b$, $c<w<\sqrt{1+s^2}$ with $dx=2s\,ds/h$. Use the even and odd brackets separately. Divide both integrals by $Z\mathcal P$, using the certified $6.515<\mathcal P=N/\eta<6.530$. The earlier uniform parent-wave bound changes the normalized outgoing amplitude by at most $2\times10^{-5}/[2(1-2\times10^{-5})]<\delta=1.001\times10^{-5}$. Since $|W|\le1/2$, replace $W^2$ by $\delta+\delta^2$ in the even integral to bound the absolute error in **each** numerator. Positivity implies $20|H|\le1+Ax^2$.

The script encloses 64 Legendre nodes and weights per variable using disjoint root brackets and 90-digit interval arithmetic. Map each integration interval affinely from $[-1,1]$, with the second interval depending on $s$. On the product of Bernstein ellipses of parameter 2, each standardized coordinate has modulus at most 1.25. Then $|s|<0.95$, $\operatorname{Re}(1+s^2)>1.49$, and $|\sqrt{1+s^2}-c|<0.15$ by rationalizing. Hence $|w|<1.42$, $|x|<3.2$ and $|\xi|<25$. The entire transform satisfies $|W|^2\le\exp(25)/4$. Bounding the polynomial brackets by $10^4$ and $(1-x^2)^2$ in modulus by 130 gives the common bound $\exp(50)$ including Jacobians. The [timing study's tensor Chebyshev estimate](../HDBLAST_TIMING_20261215/README.md) adds $64\exp(50)2^{-128}$ per integral, including the error integral.

## 4. How much information does a detector retain?

For independent tagged conversions with equal priors use the likelihood ratio of the two conditional laws $g_\pm$. Their Bhattacharyya affinity is $B=\int\sqrt{g_+g_-}$, with a sum for bins. Minimum average error is at most $B^n/2$ since the smaller likelihood is bounded by the geometric mean. The table gives **numerical Born estimates** of sufficient counts $\lceil\log(0.1)/\log B\rceil$. Section 3 separately bounds one threshold in the full model.

| Measurement | $1-B$ | Sufficient conversions |
|---|---:|---:|
| Signed momentum $w$ | $2.6020\times10^{-6}$ | 884,916 |
| Kinetic energy, equivalently $\lvert w\rvert$ | $2.3143\times10^{-6}$ | 994,917 |
| Twelve signed bins | $2.3358\times10^{-6}$ | 985,792 |
| $w>1.241$ | $7.3044\times10^{-7}$ | 3,152,342 |
| Forward versus reflected | $2.5248\times10^{-9}$ | 911,993,935 |

A 4,096-cell scan followed by local refinement found $c\simeq1.240996$ for maximizing $1-B$ among signed thresholds. This is a numerical search. Direct binomial likelihood tests at the rounded cut and at zero give estimated 5% crossings near 1.85 million and 536 million conversions. The twelve bins retain about 90% of the full $1-B$. Their eleven boundaries are

$$
 -0.72,-0.54,-0.35,1.08,1.15,1.17,1.21,1.23,1.25,1.30,1.32.
$$

With independent centered Gaussian error on $w$ of standard deviation 0.01, the twelve-bin sufficient count rises to 1.14 million. At 0.1 it reaches 11.54 million. [The CSV](recoil.csv) includes both directional Kullback–Leibler divergences in nats. The final three columns give upper-bin probabilities and a binomial count estimate, with zero for inapplicable or unevaluated entries.

## 5. Can the recoil law identify an unknown input?

Under this fixed kernel the **exact positive recoil tail** is injective on incident energy densities supported in the band. Put $t=w^2-1$ for $w>0$. On $a\le t\le b$ the observed density takes the triangular form

$$
 G(t)=\int_t^b K(t,y)f(y)\,dy,\qquad
 K(t,y)=\frac{k_{\rm exact}(\sqrt{1+t},y)}{2\sqrt{1+t}},
$$

where $k_{\rm exact}$ is the full scattering density in the units of $k$ above and $f$ is the incident density in $dy$ divided by its mean conversion probability in units of $\eta$. Normalization recovers that scale. On the diagonal the Born phase satisfies $u=|\xi|/2=q\sqrt{2m}/[2(\sqrt{1+y}+\sqrt y)]<4.85$. Here $W(2u)$ decreases to $1/4$ on $[0,\pi]$ by differentiation under the integral. For $\pi<u<4.85$,

$$
 W(2u)=\frac{\pi^2}{2u(u+\pi)}\frac{\sin(u-\pi)}{u-\pi}>0.06
$$

using $\sin z/z\ge1-z^2/6$. The amplitude correction above preserves a positive diagonal floor. At fixed $y$ the exact overlap is a Fourier integral of the bounded parent wave times the compact spatial window. Thus $\partial_t K$ stays bounded since $w\ge1$. Differentiation of $G$ gives a Volterra equation of the second kind. Two solutions differ by $j$ with $|j(t)|\le C_0\int_t^b|j(y)|dy$ almost everywhere, forcing $j=0$. This proves uniqueness for the ideal law. Differentiation amplifies noise. Known Gaussian blurring of the full signed law is also injective by its nonvanishing Fourier multiplier, with unstable deconvolution. Finite bins alone cannot determine an arbitrary density, and none of these marginal measurements recover an incident spectral phase.

## Reproduction

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B recoil.py
~~~

Use NumPy, SciPy and mpmath. Append `--write` to refresh the CSV. The script compares orders 40 and 80, reversing integration order and checking normalization and two recoil moments against a direct spatial transform. It integrates Gaussian bin probabilities with normal CDF differences. Numerical binomial estimates sum from the mode through 14 standard deviations plus 30 counts on each side. Only the separate bounds in sections 1 and 3 use rational or interval error control.

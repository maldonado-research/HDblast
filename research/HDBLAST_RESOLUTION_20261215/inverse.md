# Which way does energy flow if the source state is unknown?

[Timing example](../HDBLAST_TIMING_20261215/README.md) · [Finite source](../HDBLAST_WORK_20261215/clock.md) · [Checks](inverse.py)

**The mean pair energy determines the direction of transfer. Recovering the incoming energy distribution is a harder problem.** In the finite scattering model below, even the upper part of an ideal pair spectrum determines that distribution, but inversion amplifies small errors. A calibrated mean avoids that amplification. We quantify what a detector that retains just one bit per conversion can do without a model for the incoming state.

## 1. A direct measurement

Keep the static Hamiltonian and all parameters of the [timing example](../HDBLAST_TIMING_20261215/README.md). In units of the gap $d=\Omega-P$, let $y$ be the incoming kinetic energy of the auxiliary coordinate and $s=\sigma/d$ label a pair of energy $P+ds$. The incoming band is $a=0.005\le y\le b=0.835$. Energy conservation gives $0\le s\le1+y\le B=1.835$. Let $\nu$ be the pair spectrum conditional on conversion, assuming the conversion probability $N>0$. Then

$$
 \gamma=\frac{\Delta}{dN}=\int (s-1)d\nu(s),\qquad
 \frac{\Delta}{\Omega N}=(1-v)\gamma,\qquad v=P/\Omega=\sqrt{0.9996}.
$$

Thus the exact sign is available from one moment. For two candidate spectra the difference of these means is at most their Wasserstein distance $W_1$ in $s$ units, since the difference of expectations is bounded by the expected absolute difference under any coupling. For a calibrated detector output $Z$ with $|\mathbb E[Z\mid s]-s|\le\epsilon$ uniformly, the population mean $\mathbb E[Z]$ minus one determines the sign whenever its magnitude exceeds $\epsilon$. This assumes representative sampling of conversions. Missing events, clipping and energy-dependent selection can bias the mean. Independent centered blur of any finite first moment preserves it without deconvolution.

## 2. An optimal universal binary measurement

Draw an independent threshold uniformly on $[0,B]$ for each converted pair. Retain just the bit indicating that $s$ exceeds the threshold. Discard the threshold value. Its success probability is $(1+\gamma)/B$. This also works with bounded blur $|Z-s|\le w$ by drawing on $[-w,B+w]$ and comparing $Z$ with the threshold. The probability becomes $(\mathbb E Z+w)/(B+2w)$.

Consider a memoryless detector with one fixed response probability $r(s)$ of producing a one. Suppose the probability of a one should determine the sign for **every** distribution on $[0,B]$ with nonzero mean shift. This requirement includes distributions outside our specific scattering model. Then $r$ must be affine with nonzero slope.

Indeed, if two mean-one laws gave different probabilities, mixing each with a small common fraction of a point mass at zero would produce an interval of attainable probabilities at negative shifts, by also mixing the two resulting laws. Mixing instead with the same small fraction at $B$ gives an overlapping interval at positive shifts. Hence all mean-one laws give the same probability $r(1)$. For any $s<1<t$, apply this to the two-point law on $s,t$ with mean one. It gives

$$
 \frac{r(s)-r(1)}{s-1}=\frac{r(t)-r(1)}{t-1}.
$$

The slope must therefore be constant and nonzero. Conversely, every such response suffices for the exact sign. Any affine response with values in $[0,1]$ can be simulated from the uniform-threshold bit by outputting a one with probability $r(0)$ or $r(B)$ according to that bit. In this precise sense the uniform-threshold bit is at least as informative as every universal single-bit response. Retaining thresholds, adapting them or exploiting restrictions on the source laws defines a different experiment.

For $n$ independent converted pairs, compare the bit fraction with $(1+w)/(B+2w)$. For $|\gamma|\ge g>\epsilon$, the one-sided Hoeffding bound gives

$$
 \Pr(\text{wrong sign})\le
 \exp\!\left[-\frac{2n(g-\epsilon)^2}{(B+2w)^2}\right].
$$

At $w=\epsilon=0$, the two timing states have $1.609\times10^{-5}<|\gamma|<1.775\times10^{-5}$. Thus **19.5 billion conversions suffice** for a sign error at most 5% by this conservative bound. The next section gives a necessary sample size for this binary readout. Both calculations concern independent preparations in the model.

## 3. An obstruction even with ideal resolution

In the timing example replace $\pm20H$ in the incident densities by $\pm20\theta H$, $0<\theta\le1$. At each $\theta$ the two reflected real energy amplitudes give identical free arrival statistics. The conversion probability also stays fixed, and the signed mean scales by $\theta$. Writing the two incident densities as $p_0(1\pm\theta F)$ gives

$$
 F(x)=\frac{20H(x)}{1+A x^2},\qquad
 H(x)=x^3-x/3-C(x^5-5x/33),\qquad |F(x)|<1/4 .
$$

Here $x=(y-0.42)/0.415$. For the last inequality use the [interval bounds](../HDBLAST_TIMING_20261215/certificate.py) $A>28.28$, $1.1644<C<1.1646$. At both endpoints for $C$, the degree-five Bernstein coefficients of $1+28.28x^2\pm80H(x)$ on the 16 equal cells of $[0,1]$ are positive. The smallest is $18791/9011200$. This proves positivity by the Bernstein convex combination property, linearity in $C$ and reflection.

All these measurements refer to separate ensembles. An ideal energy measurement on converted pairs, followed by any common detector response, acts through a positive kernel on the incident energy probabilities. This follows from total energy conservation and summing over the outgoing auxiliary motion. Normalization by the equal conversion probabilities therefore gives two output laws $\nu_0(1\pm\theta G)$ with $|G|\le1/4$. Their affinity $\int\sqrt{d\nu_+\,d\nu_-}$ is at least $\rho=\sqrt{1-\theta^2/16}$. With a separate outcome recording each nonconversion the per-incident-parent bound is $1-N(1-\rho)$.

If the single-record affinity is at least $r$, then for $n$ independent records it is at least $r^n$. Factoring the density difference as a product of the sum and difference of square roots and applying Cauchy–Schwarz bounds total variation by $\sqrt{1-r^{2n}}$. The minimum error with equal prior probabilities is half of one minus total variation. Consequently an error at most $\alpha<1/2$ under each state requires

$$
 n\ \ge\ \frac{\log[4\alpha(1-\alpha)]}{2\log r}.
$$

At $\theta=1$, $\alpha=0.05$, this weak but general bound requires at least 26 converted records, or over 400 million incident parents when recording successes and failures with $N<6.530\times10^{-8}$. For the uniform-threshold bit with exact energies the affinity is known more precisely,

$$
 r_{\rm bit}=
 \frac{\sqrt{1-\gamma^2}+\sqrt{(B-1)^2-\gamma^2}}{B}.
$$

This gives **over 4.4 billion converted records necessary** for the universal binary measurement. This stronger bound is specific to the information retained by that measurement. The limit $\theta\to0$ in the general bound rules out a uniform finite sample guarantee over unknown states of arbitrarily small nonzero shift, even with perfect energy resolution.

## 4. Uniqueness of the incident energy density at finite coupling

Take right-moving incidence, $\eta=10^{-8}$, cutoff $4d$, mass $M=md$ with $m=0.84$, and $h(t)=\sin^2(\pi t/q)$ on $0\le t\le q=8$, where $t=dQ$ is a spatial coordinate. Write $\psi_y$ for the exact incoming parent-channel wave with incident amplitude one and speed $u_y=\sqrt{2y/m}$. For incident density $f(y)$, the **unnormalized** spectrum divided by $\eta$ on the upper strip $s=1+x$, $a\le x\le b$, is

$$
 G(x)=\int_x^b \frac{K(x,y)f(y)}{\sqrt{y-x}}dy,
\qquad
 K(x,y)=\frac{(1+x+v)\sqrt{m/2}}{2\pi u_y}
 \sum_{\pm}\left|\int_0^q h(t)\psi_y(t)e^{\pm i\sqrt{2m(y-x)}t}dt\right|^2.
$$

Here $x=s-1$ differs from the incident coordinate in §3. The outgoing Green functions contribute the inverse final speed, and incident flux contributes $1/u_y$. The formula includes both outgoing directions. It uses the exact parent wave because continuum channels couple only through the parent. It identifies energy **probabilities** and carries no incident phase information.

The [Neumann bound](../HDBLAST_TIMING_20261215/README.md) gives $\|\psi_y-e^{i\sqrt{2my}t}\|_\infty\le c/(1-c)$ with $c=2\times10^{-5}$. The normalized overlap at zero outgoing speed differs in magnitude from the centered Hann transform by at most $e=c/[2(1-c)]$ after division by $q$. Put $z=q\sqrt{2my}/2$. The transform

$$
 W(y)=\frac{\sin z}{2z[1-(z/\pi)^2]}
$$

decreases up to $z=\pi$ by differentiating its cosine integral. For $z=\pi+w$, $0\le w\le1.6$, it equals $\pi^2(\sin w/w)/[2(\pi+w)(2\pi+w)]$, also decreasing. The band stays below $\pi+1.6$ and $W>0.08$. Thus

$$
 K(y,y)\ge\frac{(1+a+v)\sqrt{m/2}}{\pi u_b}q^2(0.08-e)^2>0.12 .
$$

The sum over directions replaces the outgoing exponential by a cosine in the two-coordinate expression for the squared magnitude. Differentiating the cosine in $x$ costs at most $m(t-t')^2$, including the endpoint by continuity. The density $2h/q$ has variance $q^2(1/12-1/(2\pi^2))$. The product rule therefore yields

$$
 \frac{|\partial_x K(x,y)|}{2K(y,y)}\le L(y)=
 \frac{(1/2+e)^2}{2(W(y)-e)^2}
 \left[\frac1{1+a+v}+2mq^2\left(\frac1{12}-\frac1{2\pi^2}\right)\right].
$$

For integrable densities, put $g(y)=K(y,y)f(y)$ and apply the right Abel half derivative. Interchanging integrations and setting $x=t+(y-t)u$ gives almost everywhere

$$
 \mathcal D G(t)=-\frac1\pi\frac{d}{dt}\int_t^b\frac{G(x)}{\sqrt{x-t}}dx
 =g(t)-\int_t^b J(t,y)g(y)dy,
$$

$$
 J(t,y)=\int_0^1
 \frac{(1-u)\partial_x K(t+(y-t)u,y)}{\pi K(y,y)\sqrt{u(1-u)}}du .
$$

The factor $1-u$ averages to $1/2$ under this arcsine density, so $|J|\le L(y)$. The $j$th iterated integral has sup norm bounded by $(\int_a^b L)^j/j!$ by ordering its variables. The $L^1$ operator norm for $j\ge1$ is at most $(b-a)\|L\|_\infty(\int_a^b L)^{j-1}/(j-1)!$ by integrating first over the starting coordinate and bounding the last factor by $\|L\|_\infty$. Thus the inverse series converges for all integrable densities. A 64-cell right sum for the increasing $L$ gives $\int L<15.2$. For bounded densities this gives the stability estimate

$$
 \|f_1-f_2\|_\infty
 \le \frac{e^{15.2}}{0.12}\|\mathcal D(G_1-G_2)\|_\infty .
$$

This conservative bound uses a norm that already controls a half derivative. It gives no comparable stability in raw spectral $L^2$. Indeed, removing a strip $y-x<\delta$ leaves a square-integrable kernel, and the removed operator has $L^2$ norm at most $2\|K\|_\infty\sqrt\delta$ by the row and column integral bounds. The forward operator is compact. Equal positive backgrounds with opposite fixed-amplitude, zero-mean sine ripples of increasing frequency on the band remain separated in $L^2$ while their spectra approach one another. The same compactness argument covers the entire output band. A known conversion count gives the absolute scale, or a conditional spectrum can be inverted up to scale and the incident density normalized. Different couplings or a band reaching a transform zero require a new diagonal check.

Run **python3 -I -B inverse.py** with Python 3.12 and mpmath to check the constants, including exact rational Bernstein arithmetic. The timing bounds are inputs from the earlier certificate. This experiment illustrates an identifiability limit in a static auxiliary system. Its sample sizes depend on the chosen measurement and give no observational forecast for cosmology.

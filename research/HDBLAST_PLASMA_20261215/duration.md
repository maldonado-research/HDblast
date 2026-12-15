# Can the first mode fill in the available time?

[Study guide](README.md) · [Code](duration.py) · [Four comparisons](duration.csv) · [Time-local free model](source.md) · [Reversible phase diagnostic](onset.md)

**In a finite-duration calculation of spontaneous emission, no mode in the original on-shell momentum band reaches unit occupation by the earlier free-emission deadline.** This compares two prescriptions for the same initially empty daughter sector. It tests the time resolution of energy conservation in the decay. It does not include the nonlinear Bose feedback in the separate reversible model.

| $\eta$ | Horizon $T$ in $\ln a$ | Upper bound at the first free mode | Upper bound for all $k\ge c_-$ |
|---:|---:|---:|---:|
| $10^{-10}$ | 0.31486 | 0.834 | 0.982 |
| $10^{-8}$ | 0.0258997 | 0.02922 | 0.02995 |
| $10^{-6}$ | 0.00253203 | 0.002656 | 0.002663 |
| $10^{-4}$ | 0.000252628 | 0.0002631 | 0.0002632 |

Each horizon rounds up the [free first-crossing bracket](source.csv). The bounds, also rounded upward, apply throughout the interval. The unit in both calculations is the mean per-state scalar occupation. At finite time the model also permits momenta $k<c_-$, so the comparison does **not** exclude earlier occupation at other momenta.

## 1. A specified finite-time experiment

Use the [same expansion and momentum units](source.md) as the one-way histories. Keep the background external. Let $v=\ln a$, $q=H_{\rm Hub}/(gm)$, $g=5.1\times10^{-7}$, $q_i=20$, $\mu=0.01$, $\kappa=\sqrt{1-4\mu^2}$ and $p_*=\kappa/2$. A parent crosses the source at $z$ with comoving momentum $P=p_*e^z$. At $v\ge z$ use conformal time $d\chi=e^{-v}dv/(gq)$ in units of $1/m$ and comoving energy $\Omega=\sqrt{P^2+(a\mu)^2}$. Daughter momenta $k,y$ are now **both comoving**, in units of $m$. Let $c_-=(1-\kappa)/4$.

Use a leading adiabatic positive-frequency spinor for the parent, a massless chiral lepton and a massless conformally coupled scalar, with a local Yukawa vertex. Keep the first nonzero transition probability in that vertex. Parents in different modes add incoherently. They are unpolarized. Ignore all later stimulation, blocking, rescattering and inverse decay. Include a common time envelope $w$ per parent with $|w|\le1$, independent of emission direction. It may encode survival or switching. Truncating it to zero after any observation time allows the same bounds through $T$.

At a fixed parent, integrate the lepton angle with $y=|\mathbf P-\mathbf k|$. The interval is $[|P-k|,P+k]$. Up to time-independent spin phases, the two helicity terms have squared weights

$$
 |M_\pm|^2=(\Omega\pm P)y(1\mp\cos\theta_L)/2,\qquad
 \cos\theta_L=(P^2+y^2-k^2)/(2Py).
$$

These are the right-chiral parent spinor norms times the angular spin overlaps, with spin averaging included. Their sum is

$$
 W_M=\Omega y-(P^2+y^2-k^2)/2
 =\tfrac12[(a\mu)^2+k^2-(\Omega-y)^2].
$$

In conformal variables the Yukawa vertex has no residual scale factor after rescaling both fermions by $a^{3/2}$ and the scalar by $a$. The factors $1/(2\Omega),1/(2y),1/(2k)$ from mode normalization and $2\pi k^2\,dk\,y\,dy/(Pk)$ from angular phase space give a probability density in $k$ of the form

$$
 \frac{d\mathcal P}{dk}=\frac{2|Y|^2}{32\pi^2P}
 \int_{|P-k|}^{P+k}dy
 \sum_\pm\left|\int_{\chi(z)}^{\chi(T)}
 \frac{w M_\pm}{\sqrt{\Omega}}\,
 e^{i\int^\chi(\Omega-k-y)d\chi'}\,d\chi\right|^2 .
$$

Here the two weak components give the leading factor 2 and $|Y|^2=16\pi\eta$ for an isolated parent. We prescribe this kernel as the comparison model. Particle number over a finite interval can include virtual dressing and switching transients. No asymptotic measurement prescription is assumed.

**Normalization check.** The local golden rule replaces the squared time integral by $2\pi\int d\chi\,|w|^2 W_M\delta(\Omega-k-y)/\Omega$ after summing over helicities. On shell $W_M=(a\mu)^2/2$. Thus at unit weight the allowed rate per $d\chi\,dk$ is $\eta(a\mu)^2/(P\Omega)$, uniform over a band of width $P$. This integrates to the time-dilated rate used in the free model.

For comparison let $S(z,v,k)$ be the contribution to the local scalar occupation per $dz\,dv$ **with unit weight and the angular support restriction removed**. Use the maximum number of parents from the filled shell. With $N=160$, $g_H=4$, $\beta$ as in the [initial state](bound.md), $E=\Omega/a$ and $C_1=\eta\mu^2/(gQ)$, this gives

$$
 S=\frac{N\beta}{4g_H k^2}\frac{2\kappa^3 e^{3z}}{\beta}
 \frac{\eta\mu^2}{P g q E}
 \le\frac{80 C_1\kappa^2}{k^2}e^{z+5v/2}.
$$

We used $E\ge e^{z-v}/2$ and $q\ge Qe^{-3v/2}$ with $Q^2=q_i^2-W-\kappa^3(e^{3T}-1)/(3\beta)+We^{-T}$, where $W$ is hidden comoving energy. This is an upper comparison measure, even where the actual on-shell rate is zero.

## 2. A bound from the angular integral

Define $b(k,P,v)$ as the angular integral of $W_M$ divided by $k(a\mu)^2$. For $k\le P$, the mean of $W_M$ over $y=P+s$, $-k\le s\le k$, is $P(\Omega-P)+k^2/3$. Thus

$$
 b/k\le R(k)=1/k+2k/(3\mu^2).
$$

For $k>P$ the interval has width $2P$ and the mean is $\Omega k-2P^2/3$. Hence $b/k\le2P\Omega/(a^2\mu^2 k)\le1/\mu^2$, using $P/a\le p_*$, $\Omega/a\le1/2$ and $k>P\ge p_*$.

Apply the triangle inequality in the Hilbert space of angles and helicities to the time integral before squaring. Relative to the unrestricted golden measure, the norm under the time integral in $dv$ is bounded by $\sqrt{S\, (d\chi/dv)\, k b/\pi}$. If $b/k\le R_0$ over the domain of interest, using $d\chi/dv\le e^{v/2}/(gQ)$ and integrating over births gives

$$
 f_H^{\rm finite}(k)\le \frac{80 C_1\kappa^2}{\pi g Q}R_0
 \int_0^T e^z\left(\int_z^T e^{3v/2}dv\right)^2 dz .
$$

For $k\ge k_s=1.05c_-$ use $R_0=R(k_s)$. Convexity bounds $R$ on $[k_s,p_*e^T]$ by the larger endpoint, and the code checks that $R(k_s)$ also exceeds $1/\mu^2$.

**Location of a first free mode.** On shell the lower comoving edge of a decay is at least $c_-e^v$. The first free mode must therefore receive its contributions by $u=\min(T,\ln(k/c_-))$. Integrating the bound on $S$ through $u$ and using $k\ge c_-e^u$ gives

$$
 1\le 40 C_1\kappa^2 u^2 e^{7u/2}/k^2
 \le 40 C_1\kappa^2 u^2 e^{3T/2}/c_-^2 .
$$

Consequently $k\ge k_0=c_-\exp[c_-\sqrt{e^{-3T/2}/(40C_1\kappa^2)}]$. All on-shell angular intervals contain $c_-e^{2T}$ in the four tests. Their lower endpoints are at most this value and their upper endpoints at least $(1+\kappa)/4$. Beyond this common momentum the free spectrum can only decrease because each packet contributes a constant times $1/k^2$ until its upper edge. Thus the first free maximum has $k\le c_- e^{2T}$. Use $R_0=R(k_0)$ on this interval, checking both endpoints. This proves the third column without assumptions about cancellations between times.

## 3. Tightening the bound at the soft edge

For $c_-\le k\le k_s$, write $s=y-P$, $d=(k^2-s^2)/(4P)$. The helicity weights are $(\Omega-P)(P+s-d)$ and $(\Omega+P)d$. The first separates into a time factor and an angular factor. Bound the latter by $P+k$. Since $\Omega-P=(a\mu)^2/(\Omega+P)$, the first squared weight is at most $(a\mu)^2(1+k_s/p_*)/2$. The angular mean of the second is $(\Omega+P) k^2/(6P)$, at most $(a\mu)^2(k_s/\mu)^2$ because $\Omega/P<2$ here.

For the first term, after removing its angular prefactor, the only angle-dependent time phase is $e^{-is\chi}$. Set $L=\chi(T)-\chi(z)$. Averaging its squared time integral over $s$ gives a quadratic form with kernel $\sin(k(\chi-\chi'))/[k(\chi-\chi')]$. The operator norm is at most its Hilbert–Schmidt norm. Using $(\sin x/x)^2\le1-x^2/3+2x^4/45$ from the degree-six lower Taylor bound for $\cos(2x)$, then averaging the second and fourth powers of time differences over the square, gives the norm bound

$$
 L\sqrt{1-(kL)^2/18+2(kL)^4/675}\le L\,D(kL),\qquad
 D(r)=1-r^2/36+r^4/675.
$$

The difference moments are $L^2/6$ and $L^4/15$. The polynomial decreases on $[0,2]$. Set $U=e^{T/2}$ and $A(z)=2c_-(U-e^{z/2})/(g q_i)$. The expansion bounds give $A(z)\le kL\le2k_s(U-1)/(gQ)<2$. Use $D(A(z))$ for the first helicity and ordinary Cauchy–Schwarz with length $L$ for the second. Bounding $L$ by $2(U-e^{z/2})/(gQ)$ outside the polynomial now yields

$$
 f_H^{\rm finite}(k)\le \frac{80 C_1\kappa^2}{\pi g Q c_-}
 \int_0^T dz\, e^z 2(U-e^{z/2})
 \left[(1+k_s/p_*)D(A(z))+2(k_s/\mu)^2\right]
 \int_z^T e^{5v/2}dv .
$$

For the slowest case this improves the upper bound at the edge from about 1.018 to 0.982. Together the two momentum regions give the last column.

## 4. Interpretation and checks

The first-order finite-time and the local free calculation differ at the very modes where the latter reaches unity. Neither computes the actual scalar occupation in a self-consistent plasma. In particular, the bound grows toward zero momentum below the former kinematic edge. Absence of a hit above that edge cannot exclude one below it. A sharp switch need not give a meaningful ultraviolet integral of the bare-particle spectrum. No claim about total energy or reheating follows from integrating these upper bounds. The initial state, switching, renormalization, higher orders, scatterings and inverse processes need their own treatment. The [lepton count test](bound.md) has no dependence on these short-time approximations.

Run **python3 -I -B duration.py** after **source.py**. The code evaluates the elementary integrals with 45-decimal interval arithmetic and compares them with direct SciPy quadrature. For the last integral it uses the polynomial variable $U-e^{z/2}$. The [table](duration.csv) lists $\eta,T,k_0,c_-e^{2T}$, the bound in the first-mode band, the bound above $k_s$, the bound in the soft strip, the larger of the last two and the largest allowed $kL$ in the strip. The horizons are fixed decimal inputs that exceed the numerical free upper brackets. The cited [cosmological decay and scattering studies](README.md) motivate time resolution in expanding backgrounds. The kernel and bounds here belong to this controlled comparison.

# What happens as the switching time shrinks?

[Study guide](README.md) · [Reproduction code](ramps.py) · [24 comparisons](ramps.csv) · [Pair spectrum](../HDBLAST_SOFT_20261215/window.md) · [Intermediate work](work.md)

**A common ramp duration makes the final pair count and energy finite, even when new parents arrive arbitrarily close to readout.** Shorten that duration $\tau$ toward zero and the pair count grows logarithmically while the pair energy grows as $1/\tau$. In the shortest observation interval tested here, the ratio of pair energy to the corresponding free parent energy rises from 1.41 to 1685 across the six ramp durations.

These are coefficients of a first-order model with an externally imposed switch. The large ratios measure sensitivity to the preparation and readout. Inferring heat received by a microscopic plasma would require modeling the source of work and the subsequent reactions.

## 1. Setting and result

A parent of age $L$ has been active from $t=0$ to $t=L$ in conformal time. Take $0<L\le L_m$ with fixed $L_m>0$. Write $A(L)\ge0$ for a fixed bounded continuous birth density per unit conformal age and $M=\int_0^{L_m}A(L)\,dL>0$. Per-birth quantities carry the subscript $L$, and their totals use the measure $A(L)dL$.

The parent momentum $P$ is fixed along its trajectory but may depend on birth. Put $d(t)=\Omega(t)-P$, $b_\pm(t)=\sqrt{1\pm P/\Omega(t)}$, $V(t)=(b_+,b_-)e^{i\phi(t)}$, $\phi'=d$. Thus $|V|^2=2$. Assume $P$ and $V,d$ with their first two time derivatives are uniformly bounded over births, as for the expanding background in §7 on a compact interval with positive mass. Assume measurable dependence on birth. The final values are $\Omega_r=\Omega(L)$ and $d_r=d(L)$, with $d_b=d(0)$ at birth. The dimensionless parameter $\eta$ sets the rest width $\eta\mu m$. Here $m$ sets the energy unit and $\mu m$ is the parent mass. Keep the [pair spectrum](../HDBLAST_SOFT_20261215/window.md) with leading adiabatic spinors, massless daughters, a common amplitude for both helicities and incoherent addition of independent transitions. The interaction envelope is

$$
 h(t)=R(t/\tau)R((L-t)/\tau),\qquad
 R(x)=\begin{cases}
 0&x\le0,\\
 3x^2-2x^3&0<x<1,\\
 1&x\ge1.
 \end{cases}
$$

Use a common $\tau$ for every $L$, including cases where the ramps overlap. With $E_L$ the comoving pair energy and $\Delta_L=E_L-\Omega_r N_L$, define $E,N,\Delta$ by integration. Then

$$
 \boxed{
 \frac{\tau E}{\eta M}\ \longrightarrow\ \int_0^1 R'(x)^2dx=\frac65,\qquad
 \frac{N}{\eta M\ln(L_m/\tau)}\ \longrightarrow\ \frac1\pi .
 }
$$

The same leading energy limit holds for $\Delta$. More precisely let $B_-=b_-^2(0)+b_-^2(L)$ and define the birth-dependent coefficients

$$
 c_E=\frac{2(d_b+d_r)+2P+P B_-}{2\pi},\qquad
 c_\Delta=\frac{2d_b+P B_-}{2\pi}=c_E-\frac{\Omega_r}{\pi}.
$$

For $Z=E,\Delta$,

$$
 \frac{Z}{\eta}=\frac{6M}{5\tau}+
 \ln(L_m/\tau)\int_0^{L_m}A(L)c_Z(L)\,dL+O(1),\qquad
 \frac{N}{\eta}=\frac{M}{\pi}\ln(L_m/\tau)+O(1).
$$

In particular $E-\Delta$ uses $\Omega_r$ weighted by each corresponding transition probability. The resulting comparison counts only the parents weighted by their transition probabilities. Section 6 shows that each displayed $O(1)$ remainder approaches a constant.

## 2. Fourier moments and the count

Extend $f=hV$ by zero. Use $\widehat f(\sigma)=\int f(t)e^{-i\sigma t}dt$, $m_j=\int_0^\infty\sigma^j|\widehat f|^2d\sigma/(2\pi)$, and $m_{j,-}$ for the minus component alone. The reduced pair density gives

$$
 \frac{N_L}{\eta}=\frac12(m_1+2P m_{0,-}),\qquad
 \frac{E_L}{\eta}=\frac12(m_2+P m_1+2P m_{1,-}+2P^2m_{0,-}).
$$

These are final readout moments after the two ramps. For each $\tau>0$, $h\in H^1_0(0,L)$ and $\|h'\|_2^2\le(4/\tau)\int_0^1 R'^2$, giving uniform finite moments by Parseval. The per-birth $O(1)$ bounds in §§2–3 are uniform in $0<L\le L_m$, $0<\tau\le L_m$.

For a scalar or vector $g$, define

$$
 \mathcal A(g)=\int_{\mathbb R}|\sigma|\,|\widehat g(\sigma)|^2\frac{d\sigma}{2\pi}
 =\frac1{2\pi}\iint_{\mathbb R^2}\frac{|g(t)-g(s)|^2}{(t-s)^2}\,dt\,ds.
$$

The last equality follows by Parseval on translates and the integral of $2(1-\cos(\sigma x))/x^2$ over the line. Put $\ell=\ln_+(L/\tau)=\max(0,\ln(L/\tau))$. The contribution to the double integral from two times inside the interval is $O(1)$ for $g=h$ or $hV_j$. For $h$, separations $u\le\tau$ use $\int |h(t+u)-h(t)|^2dt\le u^2\|h'\|_2^2$. At larger separations with both times inside, at least one must lie in an end region of width $\tau$ for the difference to be nonzero. This bounds the integral in $t$ by $4\tau$. Multiplication by $V_j$ adds a bounded contribution by its uniform Lipschitz bound.

For $g=hV_j$ the exterior contribution to $\mathcal A(g)$ is exactly

$$
 \frac1\pi\int_0^L h(t)^2 b_j(t)^2
 \left(\frac1t+\frac1{L-t}\right)dt
 =\frac{b_j(0)^2+b_j(L)^2}{\pi}\ell+O(1).
$$

Indeed at the first endpoint replace $b_j(t)^2$ by $b_j(0)^2$ at bounded cost, and similarly at the other end. On $0<t<\tau$ the factor $h(t)\le3(t/\tau)^2$ controls the apparent singularity. When $L\ge2\tau$, $h=1$ between the two ramps, giving the logarithm. For $L<2\tau$ the entire integral is bounded.

The signed full-line first moment of $hV_j$ is $\int h^2 b_j^2 d\,dt$ by Parseval, hence bounded. Its average with $\mathcal A(hV_j)$ gives the positive half-line first moment. Consequently

$$
 m_1=\frac2\pi\ell+O(1),\qquad
 m_{1,-}=\frac{B_-}{2\pi}\ell+O(1),\qquad
 \mathcal A(h)=\frac2\pi\ell+O(1).
$$

The last formula follows by taking the multiplier equal to one. Since $m_{0,-}=O(1)$ the asserted count follows per birth with $\ell$ replacing $\ln(L_m/\tau)$.

## 3. The energy and its subleading logarithm

Write the real inner product on the positive frequency half-line as $J(U,W)$, so $m_2=J(f',f')$. For the convention above,

$$
 J(U,W)=\tfrac12\operatorname{Re}\int U\cdot\overline W\,dt+
 \frac1{2\pi}\operatorname{PV}\iint
 \frac{\operatorname{Im}(U(t)\cdot\overline{W(s)})}{t-s}\,dt\,ds .
$$

Set $U=h'V$ and $W=hV'$. Then $J(W,W)=O(1)$, and

$$
 J(U,U)=\|h'\|_2^2+O(1).
$$

For the latter estimate, $|V|^2=2$, the imaginary part of $V(t)\cdot\overline{V(s)}$ is bounded by a constant times $|t-s|$, and $\int|h'|\le2$. The cross term is at most $O(\tau^{-1/2})$ by Cauchy–Schwarz, already sufficient for the leading limit. A sharper estimate identifies the logarithm.

Since $\operatorname{Re}(V\cdot\overline{V'})=0$ and $\operatorname{Im}(V(t)\cdot\overline{V'(s)})=-2d(t)+O(|t-s|)$,

$$
 J(U,W)=-\frac1\pi\int h'(t)d(t) Hh(t)\,dt+O(1),
 \qquad Hh(t)=\operatorname{PV}\int\frac{h(s)}{t-s}\,ds.
$$

The error is bounded by a constant times $\|h'\|_1\|h\|_1$. The kernel $H$ has multiplier $-i\pi\operatorname{sgn}(\sigma)$. By symmetry under reflection about $L/2$, $h'$ and $Hh$ are both odd. Their product is even. Thus replace $d(t)$ by $(d(t)+d(L-t))/2$. On the support of $h'$ this differs from $\bar d=(d_b+d_r)/2$ by $O(\tau)$, including the overlap regime. The replacement costs $O(\tau\|h'\|_2\|Hh\|_2)=O(\sqrt{\tau L})$. Parseval now gives

$$
 \int h'Hh\,dt=-\pi\mathcal A(h),\qquad
 m_2=\|h'\|_2^2+2\bar d\,\mathcal A(h)+O(1)
     =\|h'\|_2^2+\frac{2(d_b+d_r)}{\pi}\ell+O(1).
$$

Combining the moments yields $Z_L/\eta=\|h'\|_2^2/2+c_Z\ell+O(1)$ for both $Z_L=E_L,\Delta_L$, as claimed. The sign of the logarithmic term can also be checked when the frequency $d$ is constant, by translating the spectrum of $h$ by $+d$.

## 4. Integrating the age distribution

For $L\ge2\tau$ the ramps are disjoint, so $\|h'\|_2^2=12/(5\tau)$. At $0<L<2\tau$ the uniform $O(1/\tau)$ bound on this squared norm gives only $O(1)$ after integrating over the overlap region. Further, $\left|\ell-\ln(L_m/\tau)\right|\le|\ln(L/L_m)|$, integrable at zero. This proves the ensemble formulas for fixed bounded $A$.

The bounded correction from the overlapping ramps in the derivative term alone can be found exactly. Let $D(x)=\int_0^x|\partial_y[R(y)R(x-y)]|^2dy$, so $\|h'\|_2^2=D(L/\tau)/\tau$. Changing variables to $y$ and $x-y$ in the integral over $0<x<2$ yields

$$
 \int_0^2D(x)dx=
 2\int_0^1 R'(y)^2\left(\int_0^1 R(s)^2ds+1-y\right)dy
 -2\left(\int_0^1 R R' dy\right)^2=\frac{557}{350}.
$$

Here $\int R^2=13/35$ on the unit interval. Continuity at zero gives $\int A\|h'\|_2^2dL/2=6M/(5\tau)-1123 A(0)/700+o(1)$. This is only one contribution to the bounded remainder of the energy.

## 5. The very youngest parents

Take $\lambda=L/\tau\to0$ with $L\to0$. For $r=t/L$ one has the exact expression for $\lambda\le1$,

$$
 h(Lr)=\lambda^4 p(r)
 \left[1-\frac{2\lambda}{3}+\frac{4\lambda^2r(1-r)}9\right],\qquad
 p(r)=9r^2(1-r)^2.
$$

Hence $\lambda^{-4}f(Lr)=p(r)V(0)+O(\lambda+L)$ in $H^1_0(0,1)$ by uniform time regularity. The moments of orders 0, 1, 2 are continuous quadratic forms on this space, with factors $\lambda^8 L^{1-j}$ restored by time rescaling. The leading profile is real up to a constant vector of squared norm 2. The positive-frequency half of its spectrum therefore gives the full scalar norms of $p$. Direct polynomial integration yields

$$
 \int_0^1 |p'|^2dr=\frac{54}{35},\qquad
 \mathcal A(p)=\frac1{2\pi}\left(\frac{153}{140}+\frac{81}{70}\right)=\frac9{8\pi}.
$$

The two rational terms in $\mathcal A(p)$ are the interior and exterior parts of the double integral. For the interior, divide $p(r)-p(s)$ by $r-s$ before integrating its square. Thus

$$
 \boxed{
 \frac{N_L}{\eta}\sim\frac9{16\pi}\lambda^8,\qquad
 \frac{E_L}{\eta}\sim\frac{\Delta_L}{\eta}\sim\frac{27}{35}\frac{\lambda^8}{L},
 \qquad \frac{E_L}{N_L}\sim\frac{48\pi}{35L}.
 }
$$

The relative errors in these leading estimates are $O(\lambda+L)$ in the dimensionless convention. A very young parent's transition weight vanishes much faster than the mean energy per transition rises. This removes the youngest-age divergence at fixed positive $\tau$. Taking $\tau$ to zero still drives the whole ensemble toward an abruptly switched model. These final-time integrals do not remove the separate intermediate-time work subtraction discussed in [the regulated work calculation](work.md). The imposed preparation and readout remain external to the microscopic dynamics.

## 6. Why slopes at fixed ratios converge

A bounded error alone would allow persistent oscillations in the slopes. Here the bounded remainders in the ensemble laws have limits as $\tau\to0$ at fixed $L_m$. To see this, first fix any $L>0$.

* In §2, the exterior term minus its logarithm converges. For the constant endpoint weight and kernel $1/t$, the integral over the first ramp gives $\int_0^1 R(x)^2dx/x$, the flat part gives $\ln((L-\tau)/\tau)$ and the far ramp contributes $o(1)$. The nonconstant correction converges by dominated convergence. Reflection handles the other endpoint.
* For the interior integral, write $h(t)V_j(t)-h(s)V_j(s)=(h(t)-h(s))V_j(t)+h(s)(V_j(t)-V_j(s))$. After division by $t-s$, the second term is bounded and converges almost everywhere. The first term has bounded $L^2$ norm and support of vanishing area, so the cross integral tends to zero. For its squared norm, split the time interval into two halves. Between opposite halves a nonzero difference requires one time near an endpoint and hence a separation at least $L/2-\tau$. That contribution vanishes. Within each half rescale distances to its endpoint by $\tau$. The majorant is a constant times $|R(x)-R(y)|^2/(x-y)^2$ on the positive quadrant, integrable by Lipschitz continuity on bounded sets and constancy above one. Dominated convergence gives the limit. The same argument works for $h$ alone. The signed first moments and projected zeroth moments converge by bounded convergence and $L^2$ continuity.
* In §3, $hV'$ converges in $L^2$. The remainder in $J(U,U)$ after subtracting $\|h'\|_2^2$ integrates a continuous divided difference against $h'(t)dt\,h'(s)ds$. The measures $h'dt$ have bounded total variation and converge weakly to $\delta_0-\delta_L$. For $J(U,W)$, after subtracting the diagonal numerator $-2d(t)$, the remaining quotient also extends continuously by time regularity. Its integral against $h'(t)dt\,h(s)ds$ converges by the same argument. The replacement of $d(t)$ by $\bar d$ after symmetrization costs $o(1)$.

Thus the per-birth residuals after subtracting the derivative contribution and logarithms in §§2–3 converge at every positive age. The uniform bounds allow their integration against $A$. Section 4 already gives the derivative contribution through constant order. The change from $\ell$ to $\ln(L_m/\tau)$ has limit $\ln(L/L_m)$ and an integrable majorant. This proves the stronger constant-plus-$o(1)$ expansions. Taking differences between successive durations with any fixed ratio greater than one now isolates the logarithmic coefficients.

## 7. Parameters and numerical checks

Use the four horizons $T=\ln a$ from [the duration table](../HDBLAST_PLASMA_20261215/duration.csv). At each horizon take a fully occupied parent shell at birth, $q=H/(gm)=q_i e^{-3v/2}$, $v=\ln a$, $q_i=20$, $g=5.1\times10^{-7}$, $\mu=0.01$ and $\kappa=\sqrt{1-4\mu^2}$. Dimensionless conformal time obeys $dt=e^{-v}dv/(gq)$. Put $U=e^{T/2}$, $D=U-1$, $L_m=2D/(gq_i)$, $x=L/L_m$, $u=U-Dx$ and $r=t/L$. A parent born at $z=2\ln u$ has

$$
 P=\kappa u^2/2,\qquad a(r)=(u+Dx r)^2,\qquad
 \Omega(r)=\sqrt{P^2+\mu^2 a(r)^2},\qquad
 \frac{A(L)dL}{M}=\frac{6D u^5}{e^{3T}-1}\,dx .
$$

The normalized density follows from the [full-shell measure](../HDBLAST_SOFT_20261215/moments.md) proportional to $e^{3z}dz$, reversing the integration order. Set $\tau=\alpha L_m$ for $\alpha=2^{-k}$ and $k=0,2,4,8,12,16$. Each row uses the same absolute conformal ramp duration for every birth within that row. Each row describes a separately switched experiment.

The [table](ramps.csv) reports counts and energies **divided by $\eta M$**. The labels $\eta$ below select horizons. At fixed horizon the normalized calculation is independent of $\eta$.

| $\eta$ | $T$ | $E/R$ at $\alpha=1$ | $E/R$ at $2^{-16}$ | Scaled excess at $2^{-16}$ | Count slope | Excess slope |
|---:|---:|---:|---:|---:|---:|---:|
| $10^{-10}$ | 0.31486 | 1.000039 | 1.593865 | 1.0003167 | 1.0033976 | 1.00083 |
| $10^{-8}$ | 0.0258997 | 1.003713 | 16.589833 | 1.0000039 | 1.0009207 | 1.00080 |
| $10^{-6}$ | 0.00253203 | 1.040365 | 168.273169 | 0.9999819 | 1.0008201 | 1.00077 |
| $10^{-4}$ | 0.000252628 | 1.406919 | 1685.133207 | 0.9999798 | 1.0008109 | 1.00077 |

Here the slopes compare $2^{-12}$ with $2^{-16}$. In the CSV, `N`, `E` and `Delta` are the normalized totals. The column `R` is the corresponding parent energy $(E-\Delta)/(\eta M)$, distinct from the ramp function $R(x)$. The column `ratio` gives the pair energy divided by the corresponding parent energy, and `scaled_Delta` is $\tau\Delta/[(6/5)\eta M]$. The predicted `coeff_Delta` is $\bar c_\Delta=\int A c_\Delta dL/M$ from 48-point Gauss integration. For a step from $\alpha_{\rm prev}$ to $\alpha$, let $\delta$ denote current minus previous, and $K=\ln(\alpha_{\rm prev}/\alpha)$. The slope columns are

$$
 s_N=\frac{\pi}{K}\,\delta\!\left(\frac{N}{\eta M}\right),\qquad
 s_\Delta=\frac{1}{K\bar c_\Delta}\,
 \delta\!\left(\frac{\Delta}{\eta M}-\frac{6}{5\tau}\right).
$$

The first slope entries per horizon are zero placeholders. The two slopes tend to one as both durations shrink at fixed ratio. A negative excess slope at larger durations describes the change after the $1/\tau$ subtraction. The excess itself stays positive throughout the table.

### Reproduction

Run from this directory with Python 3.12, NumPy and SciPy.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -I -B ramps.py
python3 -I -B ramps.py --refine
~~~

The default run recomputes the 24 rows and checks the saved table. Add `--write` to regenerate it. The option `--source PATH` supplies a research root containing the duration study when the sibling directories are elsewhere.

* The calculation uses the [antisymmetrized time-domain projection](../HDBLAST_SOFT_20261215/moments.md) of §3. For $F(r)=f(Lr)$, $B=-i\partial_r F$, it evaluates $J(F,F),J(F,B),J(B,B)$ on $[0,1]$, multiplying each moment of order $j$ by $L^{1-j}$. No upper frequency cutoff is used. The phase integrates the binomial expansion of $\Omega-P$ through order eight in $(\mu a/P)^2<0.00076$ on this grid. The derivative uses the exact gap $(\mu a)^2/(\Omega+P)$.
* Time panels include ramp joins, with additional edges growing by a factor of three toward the middle and reflected about $1/2$. Each panel uses the cubic coordinate map $y\mapsto y^2(3-2y)$ to cluster Gauss nodes toward the edges. Orders $n,n+1$ in the two variables avoid the diagonal. Age panels begin at zero and split at $\alpha,2\alpha,4\alpha,\ldots$ up to one, using $m$ nodes each.
* The column `refinement` gives the maximum absolute relative change $|{\rm coarse}/{\rm fine}-1|$ among the four normalized totals for $(n,m)=(18,12)$ and $(26,18)$. It reaches $3.222\times10^{-8}$ or less. With `--refine`, increasing the orders again to $(32,24)$ changed the four totals by at most $1.81\times10^{-9}$ relative and the excess slope by up to $3.53\times10^{-6}$ in absolute value. This slope is sensitive to subtracting the leading term. The CSV retains extra digits for comparisons. Refinement checks are numerical diagnostics without certified error bounds.
* The script verifies normalization of the age weights and the energy balance $|E-R-\Delta|<10^{-12}E$ using table units before rounding. For $T=0.31486$, $x=1$, $\alpha=0.2$, it checks the one-parent values $N_L/\eta=6.973065631$ and $\Delta_L/\eta=1.56497603118\times10^{-5}$ to relative tolerance $5\times10^{-10}$. At the shortest horizon with $x=10^{-6},\alpha=1$ it checks both the young-parent count and excess in §5 to relative tolerance $5\times10^{-5}$.

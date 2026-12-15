# A finite bound as the empty bath starts to warm

[Study guide](README.md) · [Initial expansion](first.md) · [Thermal power and projected rate](warm.md) · [Exact checks](initial_bound.py)

**Through the first 0.01 e-fold, the visible energy lies between $0.00060\,n^2$ and $0.00072\,n^2$.** This gives a finite integral for the projected-rate estimate even though its instantaneous bound diverges at the initial time. On shells with $y\ge1$, the extra collision term contributes less than $2.4\times10^{-6}$ in summed projected occupation per shell over this interval.

Take exactly the [initial-value model](first.md), with $\eta=10^{-4}$, $0\le\Delta\le0.1$ and $y_{\max}\ge e^{0.01}$. The energy and temperature inequalities apply to both choices of rate matrix there. The projected-rate estimate uses the shared-channel choice. Assume a regular nonnegative solution with the prescribed stress and temperature relation. In particular, production uses $F^+=(1-2s)F^-+sI$ and the field loses the actual split energy of the jump. These bounds concern that rate model. They do not establish thermal equilibrium.

## 1. Uniform constants

Write $n=\log a$, $n_*=0.01$, $T=t_cV^{1/4}/a$ and $w=\eta\mu^2\sum_j r_j^2$. Within each block $G=\sum_j\gamma_j$ is the trace of the total rate $R=L+L^\dagger$. Use the [positive power matrix](warm.md) $\mathcal W=hL+L^\dagger h\succeq0$. Summing over blocks gives $\operatorname{tr}\mathcal W=w$ exactly. Let $A$ denote the gain. With $f_j=(1+e^{h_j/T})^{-1}$, the inverse power is $\operatorname{tr}(hA)=\sum_j h_j\gamma_j f_j$. The radiation equation becomes

$$
 V'=P(n)\int_0^{y_{\max}}y^2
 \frac{\operatorname{tr}(\mathcal W F-hA)}{w}\,dy,\qquad
 P(n)=\frac{2\kappa^3 a w}{N\beta gq}.
$$

Use $20/a^2\le q\le20/a^{3/2}$ and $a\le100/99$ throughout. Then

$$
 0.00132<P<0.00138,\qquad
 \frac{G}{gq}\le
 \frac{54\eta\mu(1+\Delta/2)a^2}{20g}<5.7 .
$$

The second inequality uses $h_j\ge\mu r_j$, so includes zero momentum. For the first, the grid average of $r_j^2$ lies in $[1,1.001)$ by the [finite grid variance](../HDBLAST_MIXING_BOUND_20261215/README.md). The [weighted jump bound](split.md) gives $J\ge399-(1+0.000021)(a^3-1)/(3\cdot1.477)>398.98$. Thus $\beta J/(\kappa^2a^3 q)>28$ and $s>0.99999$.

## 2. Control inverse reactions before bounding temperature

For any shell, $f_j\le1/2$ and $f_j\le E(y,n)=\exp[-\kappa y/(2aT)]$ because $h_j\ge p$. At $T=0$ set $E=0$ almost everywhere. With $0.53<t_c<0.541$,

$$
 \int_0^{y_{\max}}y^2 E(y,n)\,dy
 \le16(t_c/\kappa)^3 V^{3/4}<2.6\,V^{3/4}\qquad(V>0).
$$

The integral vanishes at $V=0$. In a block, $\|A\|\le\operatorname{tr} A\le G\min(1/2,E)$. The propagator for the homogeneous amplitude equation is contractive because $R\succeq0$. Variation of constants from an empty initial state therefore bounds the norm of any as-yet-unswept occupation by $5.7\int_0^n\min(1/2,E(y,u))\,du$. This includes shells below $y=1$ which never cross.

Fix $0<n\le n_*$ and put $U=\sup_{0\le u\le n}V(u)$. At any intermediate time $u$, use $F\preceq I$ on $1\le y\le e^u$, the preceding norm bound elsewhere and drop the inverse power. Positivity of $\mathcal W$ and $(e^{3u}-1)/3\le1.031u$ give

$$
 V'(u)\le0.00138\,u\,[1.031+5.7\cdot2.6\,U^{3/4}],\qquad
 U\le0.00069\,n^2[1.031+5.7\cdot2.6\,U^{3/4}].
$$

For $U>0$ the last right side divided by $U$ decreases with $U$. At $U_0=0.00072\,n^2$ the ratio is below one, since $U_0^{3/4}<5\times10^{-6}$. Hence $U<U_0$.

## 3. Lower energy and integrated rate

Just before a crossing, $F^-\preceq0.0285 I$ by $5.7n_*/2=0.0285$. The jump leaves $F^+\succeq(0.99999-0.0285)I$. In any block the squared norm of a homogeneous solution decreases at rate at most $5.7$ times that squared norm because $0\preceq R\preceq GI$. The least squared singular value of the propagator is thus at least $e^{-5.7n_*}$. Keeping only this homogeneous contribution gives $F\succeq0.916I$ on every swept shell, using $e^{-0.057}\ge1-0.057$.

Use only swept shells for the positive term in $V'$ and all shells for the inverse term. The swept volume in $y^2dy$ is at least $n$, so
$$
 V'\ge0.00132\,[0.916n-2.6(0.00072\,n^2)^{3/4}]
 >0.00132\cdot0.914\,n .
$$
Integration and the equation of state now give, for every $0<n\le0.01$,
$$
 0.00060\,n^2<V(n)<0.00072\,n^2,\qquad
 0.082\sqrt n<T(n)<0.089\sqrt n .
$$

In the shared-channel calculation the [warm bound](warm.md) gives
$$
 B_{\rm eff}\le5G\left(\frac{0.427}{T}+\frac{1}{2h_{\min}}\right).
$$
All shells have $G\le0.0000567$ and $h_{\min}\ge0.0095$. For $y\ge1$, $p>0.494$ improves these to $G<1.206\times10^{-6}$ and $h_{\min}>0.494$. Integrating $n^{-1/2}$ thus bounds $\int_0^{n_*} B_{\rm eff}\,dn$ by $0.000445$ in any block and by $6.35\times10^{-6}$ on $y\ge1$. On these latter shells $B_{\rm eff}<0.0032$ already for $10^{-4}\le n\le0.01$.

For $y\ge1$ the absolute projected collision rate in one block is bounded by $B_{\rm eff}\sigma_b/(5gq)$. Use the [dispersion estimate](expansion.md) $\sigma_b\le0.62\Delta\mu^2a/(\kappa y)$ and sum the three blocks. The integrated collision allowance per shell is at most
$$
 \frac{3\cdot0.62\cdot0.1\,\mu^2\cdot1.031}{5\kappa g\cdot20}
 \,6.35\times10^{-6}<2.4\times10^{-6}.
$$

Free dispersion, projector rotation and the production jump are separate contributions. The integral controls the initial interval without a uniform instantaneous cap at zero. The [cooling estimate](cooling.md) covers the later interval.

Run **python3 -I -B initial_bound.py**. The standard-library checks use rational comparisons, $3.14<\pi<22/7$, $e^x\le1/(1-x)$ for $0\le x<1$ and one positive Taylor term to bound $e^{28}$ from below.

# A continuous launch from the stationary vacuum state

[Overview](README.md) · [Source model](ports.md) · [Arithmetic](launch.py) · [Independent numerical control](ramp_check.md)

Does the increase require an abrupt jump in pressure at launch? The sharp comparison uses the original starting condition to isolate the effect of changing angular width. Here we change the preparation itself, then compare against an emitter with **exactly the same gradual power history** and an unsteered band.

## Release energy over a finite time

Use $K=800$ and $r_0=0.1$ in emitter proper time. For $s\le0$ let the layer be stationary in vacuum with zero outgoing current, $\Sigma=\Sigma_0$ and the [vacuum store](ports.md) $V=e J_0/(6b)$, where $J_0=\Sigma(g-8\Sigma)$. For $0<s<r_0$ define
$$
 w(s)=\frac{1-\cos(\pi s/r_0)}2,\qquad
 \xi(s)=\int_0^s w(u)\,du
       =\frac12\left(s-\frac{r_0}{\pi}\sin(\pi s/r_0)\right).
$$
Thereafter $w=1$, $\xi=s-r_0/2$. The mass, pressure and angular law are determined by
$$
 \Sigma=\frac{g}{8+(g/\Sigma_0-8)\exp(g\xi)},\quad
 b=A-2e\Sigma,\quad J=wJ_0=-\Sigma',\quad
 V=\frac{eJ_0}{6b}(1-wC),\quad p_e=\Sigma-2V .
$$
Use [the same angular band](ports.md) at the current $\Sigma$ with width set by **$J_0$**. Its mean cosine is $C=1-d$. The inner edge follows the original emitter clock $s$, with $h$ starting at $0.52$. The required force is $J_0-6bV/e=JC$. Pressure and current and their first derivatives match the stationary state at zero. No external pressure kick is required by this prescribed history.

## Power, pressure and entropy checks

Let $\alpha=e(g-8\Sigma)/(6b)$ and $U=\Sigma-V$. To obtain $J$, admit the low frequencies carrying the fraction
$$
 \eta=\frac{w}{1.01[1-\alpha(1-w C)]^{5/2}}
$$
of available thermal power in the band. For $0\le s\le0.1$, $0.192<\Sigma<0.203$ and $\alpha<0.24$. At fixed $\Sigma,C$, the derivative with respect to $w$ has the sign of $1-\alpha-\tfrac32\alpha w C>0$. The fraction is bounded above by its value at $w=1$, already below unity by the angular bounds. The same bound on $V/\Sigma$ as in the fully emitting case applies **only after** the ramp. During launch $0\le V/\Sigma<0.24$, sufficient for $U>0$ and $|p_e|\le\Sigma$. The unfiltered hemisphere always stays below 4350 since $U\le\Sigma_0$.

Put $B=eJ_0/(6b)$ and $Z=16\Sigma-g-2eJ_0/b$. Differentiating gives
$$
 V'=B\{w Z(1-wC)-w'C+w d'\},\qquad p_e'=-wJ_0-2V'.
$$
During the ramp $|Z|<0.70$, $0\le w'\le5\pi$, $|d'|<0.006$ and $J_0<0.205$. Thus
$$
 |p_e'|<1.73,\qquad \frac{V'}J=\frac e{6b}\left[Z(1-wC)-\frac{w'C}{w}+d'\right]<0.16
 \quad (0<s\le0.1).
$$
The second bound is one-sided. Rapid release from the store can heat the material. The relevant demand is $-T_{\rm mat} S_{\rm mat}'/J=1+V'/J$, and the low-frequency ports allow at least $1.25$. At zero power use $V'=J=0$ directly. After the ramp the width growth bound in [ports.md](ports.md) remains valid since $\xi\le s$. When steering starts the effective age is at least $0.47$, giving $b>1.66$. Through $s=0.80$ the post-ramp pressure rate stays below $0.223$ in magnitude. Consequently the earlier pressure-rate limit of **two** holds throughout, including launch.

These bounds assume a controllable negligible-entropy store, equilibrium input ports and cost-free full passage or return of each mode. They do not constrain the speed of a microscopic actuator, relaxation of the emitter, or the response to very low frequencies. The power test eventually fails for this schedule, at the [sharp threshold](ports.md) shifted later by 0.05, since the steering has ended. There is no need to extrapolate it that far to evaluate the two exposures.

## Numerical transport with the same launch on both sides of the comparison

Measure wall time from the first radial marker of the common vacuum launch. Use the same two adjacent exposures as for the sharp case. The [characteristic calculation](method.md) gives the following fractional changes relative to the unsteered gradual source. The marker can have zero energy. Using it avoids a brightness threshold to set the clock.

| Inner-edge peak deficit | Earlier mean | Late mean | Closing density | Cumulative input | Expansion work |
|---:|---:|---:|---:|---:|---:|
| 0.0036 | −3.389% | +5.102% | +0.0314% | −0.0700% | −0.0949% |
| 0.0040 | −3.834% | +5.729% | +0.0356% | −0.0795% | −0.1078% |
| 0.0050 | −4.954% | +7.276% | +0.0464% | −0.1038% | −0.1408% |

The 5.6824% benchmark falls between the first two late changes. The change of launch by itself also changes the unsteered mean, so comparisons across launches cannot isolate steering. The [retarded-grid solver](ramp_check.md) uses a different transport method. Agreement supports the numerical effect. Only the source bounds here use rigorous inequalities.

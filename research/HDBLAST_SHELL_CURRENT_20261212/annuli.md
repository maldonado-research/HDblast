# A 512-unit test of the passive electric history

**Any 512-unit interval within the checked 1,024 units already suffices for a conflict** if the charged modes extend to transverse momentum $l=0.6$ under the assumptions below. The least possible sum of charged energy densities at the two ends exceeds 17.11. The wave and its entire inherited reservoir together offer less than 16.6. This rules out preserving the prescribed field and meeting both budgets in this collisionless model, including with a correlated incoming state.

| Duration in $s$ | Transverse range | Lower bound on $D$ | Strict lower bound on endpoint sum |
|---:|---:|---:|---:|
| 1,024 | $0\le l\le0.4$ | 1,000 | 47.82 |
| 1,024 | $0\le l\le0.6$ | 1,000 | 68.54 |
| 512 | $0\le l\le0.6$ | 500 | 17.11 |

The first row sharpens the [original endpoint bound](endpoints.md) on exactly the same momentum subset. Modes at lower transverse momentum have larger guaranteed transition probabilities. We retain this information by integrating over annuli. The next two rows include two additional annuli. Adding the endpoint energies tests the two budgets simultaneously. It does not measure energy gained or date the first departure from the prescribed history.

## Assumptions and choice of interval

Use the homogeneous local field, fixed projection, spinor dynamics, and spatially averaged energy above the instantaneous filled negative levels of [the endpoint calculation](endpoints.md). The continuum weights come from the volume mean in a periodic box. The estimates apply to arbitrary initial one-body blocks allowed by fermion statistics, with unitary evolution and no reset within the tested interval. Omitted modes must contribute nonnegative energy. We use $q=0.303$, $0.28<\mu<0.287$ and both spins. The field model neglects magnetic deflection, spatial variation, collisions and escape. The energy units are physical density times $\alpha^4/E_0^2$.

On $[s_i,s_f]\subseteq[-1024,0]$, retain the original normalization of $\alpha=a/a_*$ and the direction defining $v$. Set
$$
D=\int_{s_i}^{s_f}\frac{v}{\alpha}\,ds,\qquad
b_i=-k,\quad b_f=D-k,\qquad R=8,\qquad R\le k\le D-R .
$$
The [interpolant bounds](precursor.md) give $0.99999\le\alpha\le1.00001$, $0.98\le v\le1.01$, $|dv/db|\le d_v=4\times10^{-5}$, $|d\alpha/db|\le d_a=10^{-9}$ and wave plus reservoir energy below $8.3$ throughout. They imply $D<1068$ and the lower bounds in the table. The evidence concerns the archived interpolants. For any different history these bounds are hypotheses.

The indicated momentum continuum must be present. To see how a subinterval fits within a fixed band, let $D_0$ be the integrated $v/\alpha$ before $s_i$, starting at $-1024$, and let $D_{\rm all}$ denote its integral over the full history. A mode with subinterval label $k$ has full-interval label $k+D_0\in[R,D_{\rm all}-R]$. Hence the full six-annulus set includes every required subinterval set, with no change of modes during evolution. This longitudinal band extends far beyond the [restart calculation](patch.md).

## A transition bound for each annulus

For $j=1,\dots,6$, take $(j-1)/10\le l\le j/10$. Shared boundaries have measure zero. The second column bounds the transverse gap $\rho=\sqrt{l^2+\mu^2\alpha^2}$ from above. The third bounds the modulus of the negative-to-positive transition amplitude from below for either spin.

| $j$ | $r_j>\rho$ | $p_j<\sqrt P$ |
|---:|---:|---:|
| 1 | 0.305 | 0.769 |
| 2 | 0.351 | 0.716 |
| 3 | 0.416 | 0.637 |
| 4 | 0.493 | 0.537 |
| 5 | 0.577 | 0.426 |
| 6 | 0.666 | 0.308 |

Apply the [finite crossing argument](endpoints.md) to each annulus with its own gap ceiling. Write $v_-=0.98$ and $\mu_+=0.287$. Freezing $v,\alpha$ at $b=0$ gives a whole-line Landau–Zener amplitude at least $e^{-g_j}$, where
$$
g_j=\frac{(22/7)r_j^2}{2v_-}.
$$
The central propagator error over $[-R,R]$ is at most
$$
2\left[\frac{d_v}{v_-^2}
\left(\frac{R^3}{3}+\frac{r_j R^2}{2}\right)
+\frac{\mu_+d_a R^2}{2v_-}\right]<0.016 .
$$
Each of the four tails costs at most $r_j/(2R)$ from the longitudinal change of direction. For the two actual tails the additional mass-variation error together is at most $\mu_+d_a(1068-R)/R$. The two joins cost at most $\mu_+d_a$ in total. These mass and join terms sum to less than $10^{-7}$. Consequently
$$
\sqrt P\ \ge\
\sum_{n=0}^7\frac{(-g_j)^n}{n!}
-0.016-\frac{2r_j}{R}-10^{-7}>p_j .
$$
The degree-seven Taylor polynomial is a lower bound since the eighth derivative of $e^{-x}$ is positive.

## Integrating the two-time cost

The minimum over all allowed incoming states for a single spin block obeys
$$
w_i+w_f\ge\frac{2\omega_i\omega_f}{\omega_i+\omega_f}P
>\frac{2k(D-k)}{D}p_j^2 .
$$
For $m$ annuli, the transverse integral of the probability lower bounds is
$$
F_m=\sum_{j=1}^m\frac{2j-1}{200}p_j^2,\qquad
F_4=0.030883785,\quad F_6=0.044267725.
$$
Here $(2j-1)/200$ is the integral of $l\,dl$ on annulus $j$. Summing over both spins and integrating in $k$ gives
$$
\mathcal E_i+\mathcal E_f>
\frac{q^2F_m}{2\pi^2}
\left(\frac{D^2}{3}-2R^2+\frac{4R^3}{3D}\right).
$$
The bracket is increasing for $D>2R$. Taking the indicated lower bounds for $D$ and using $\pi<22/7$ proves all three rows.

The fixed sphere of radius 1,100 in the initial comoving labels at $s=-1024$ contains even the six-annulus set. The optional constant electric subtraction in [the endpoint calculation](endpoints.md) removes less than $0.02$ in total at the two ends. Every row still exceeds $16.6$ after this adjustment. The comparison does not address other subtraction prescriptions or additional energy sources.

Run `python -I -B annuli.py` to check all numerical inequalities with [rational arithmetic](annuli.py). The program uses no external data or numerical integration.

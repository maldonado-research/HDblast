# When do two levels become odd together?

[Study](README.md) · [Response](odd.csv) · [Duration scan](odd_plot.csv) · [Crossings](odd_timing.csv) · [Second profile](odd_filter.csv) · [Calculation](odd.py)

**The same gate can give fewer joint odd counts on an excited input than on free vacuum.** The choice of timing matters. At immediate onset and duration 0.20, only the offset pulse exceeds free vacuum among the three preparations. The separation holds on all four input grids for both tested gate shapes. This is a weak-coupling prediction for four complete levels, conditional on the numerical launches.

Initially every level has an even total occupation. Under spatial inversion, precisely levels two and four change sign in the field. Inversion invariance preserves the parity of their **sum**. An odd count in one therefore requires an odd count in the other. At three levels, frequency two alone had to remain even.

We compute the dimensionless coefficient

$$
 C(d,T)=\lim_{\theta\to0}\frac{\Pr(N_2\text{ and }N_4\text{ odd after the gate})}{\theta^2}.
$$

No restriction is placed on the other occupations. The linear term in the amplitude determines this limit. The values below are coefficients, with no error estimate for replacing a finite-area probability by $\theta^2 C$.

## Two reference states

Use the [released states](../HDBLAST_PROBE_20261229/README.md) at release duration 0.15, retaining their phases, with the fourth level appended in free vacuum. The switch-only control starts from the joint ground before release. It carries excitations after release. The separate free-vacuum comparison puts **all 30 field oscillators** in their free ground states at the start of this gate.

After delay $d$, apply the [normal-ordered local quartic](../HDBLAST_BLOCKS_20261229/local.md) with coefficient $\theta g(x)/T$ at $t=d+Tx$ for $0\le x\le1$. Its angular integral uses average measure on the unit three-sphere. The default profile is $g(x)=140x^3(1-x)^3$. The [second test](odd_filter.csv) substitutes $g(x)=(8/3)\sin^4(\pi x)$ with the same area and support. This tests just the time profile. No extra frequency-dependent vertex is included.

| Finest grid, $d=0$ | Offset | Free vacuum | Switch only | Centered |
|---|---:|---:|---:|---:|
| Polynomial, $T=0.15$ | 65.008 | 82.947 | 38.221 | 36.654 |
| Polynomial, $T=0.20$ | 87.415 | 77.833 | 54.694 | 45.786 |
| Sine fourth power, $T=0.20$ | 89.303 | 81.079 | 56.135 | 47.590 |
| Polynomial, $T=0.30$ | 168.035 | 64.845 | 114.780 | 74.317 |

The shift in response has two causes that can be tested separately. Holding the **onset** at zero and increasing $T$ from 0.15 to 0.30 increases the coefficient on all 12 prepared inputs. Holding the **midpoint** at 0.15 instead decreases it on every one. The offset example then falls from 183.292 to 168.035 on the finest grid. The latter protocol starts the short gate at $d=0.075$. The calculation checks the derivative signs throughout this duration range for the polynomial profile. The free-vacuum coefficient decreases in either protocol.

At fixed onset zero the offset curve crosses the free-vacuum curve at $T$ about 0.18463 on the finest grid. The control follows at 0.23886 and the centered input at 0.28064. On **every** grid the offset alone is above the free-vacuum curve for $0.192\le T\le0.238$. Alternatively, at fixed $T=0.15$ this holds throughout $0.023\le d\le0.048$. The windows were selected from the computed curves. The crossing tables resolve these model predictions more finely than the agreement among grids.

## Delay and an initial measurement

For each of $T=0.15,0.20,0.30$ the coefficient increases with delay throughout $0\le d\le0.36-T$ on all four grids for all three preparations. The [pulse minus switch-only contrast](odd_diff.csv) increases for the offset pulse and stays above 24.42. For the centered pulse it decreases. At $T=0.15,d=0$ the centered contrast is sensitive to the grid, with +0.237 on the coarsest and −1.568 on the finest. The [earlier shell clock](../HDBLAST_PROBE_20261229/clock.md) motivates this enlarged delay interval. In the example radiation continuation only about 0.35046 remains after release. In particular, $T=0.30,d=0.15$ in the response table is a comparison outside the clock. The flag **within_auxiliary_time** uses $T+d\le0.35$ on the sample points. It tests elapsed time only.

Resolving the initial total free energy $E$ and discarding the outcome increases the response coefficient by more than 11.5% relative to the unmeasured value throughout the indicated delay intervals. Also resolving particle number $N$ increases that dephased coefficient by more than 7.9% on all rows. For example, with $T=0.15,d=0$ the finest offset input gives 65.008 unmeasured, 1136.284 after resolving $E$ and 1276.414 after resolving $(E,N)$. The switch-only input shows the same ordering. A first measurement can remove destructive interference. Neither a large coefficient nor joint odd counts by themselves identify a blast or demonstrate a plasma.

## Why only four channels contribute

The initial fourth level is empty. One insertion of the quartic must create one or three quanta there to reach the requested event. Terms with two factors of frequency one, one of two and one of four vanish by harmonic orthogonality. The remaining possibilities are listed below. Digits label the frequencies in the vertex, including both creation and annihilation at the initially occupied levels. They do not specify the final occupations.

| Channel | Low tensor ranks $(l_1,l_2,l_3)$ | Fourth-level creations $h$ | Weight $B$ | Free-vacuum coefficient before time averaging |
|---|---|---:|---:|---:|
| 1234 | (1,1,1) | 1 | 1728 | 36 |
| 2224 | (0,3,0) | 1 | 64 | 6 |
| 2334 | (0,1,2) | 1 | 2592 | 36 |
| 2444 | (0,1,0) | 3 | 48 | 12 |

Write $Y_{na}$ for the real harmonics at level $n$. In the tensor given by the angular average of four harmonics, any same-level trace reduces to a constant times the overlap of different levels, hence vanishes here. This removes Wick subtraction terms in these channels. On a separately radial input, each low multiplet goes to the indicated symmetric traceless rank under rotations of its oscillator coordinates. The four outputs are thus mutually orthogonal. This uses radial symmetry of the input, without assuming that independent multiplet rotations are symmetries of the interacting Hamiltonian.

The addition kernel is $n\chi_n$ with $\chi_n(\gamma)=\sin(n\gamma)/\sin\gamma$. The squared norm of the angular tensor is $(\prod_i n_i)m$ for four frequency labels $n_i$, with $m$ the angular mean of $\prod_i\chi_{n_i}$. As in the [earlier harmonic check](../HDBLAST_UNMEASURED_20261229/kick.md), $m$ counts common labels in the two products of characters. Multiply this norm by the squared multinomial coefficient and by $h!/8^h$ for creating $h$ fourth-level particles to get $B$. The last column further multiplies by $\prod_{n=1}^3 l_n!/(2n)^{l_n}$ from low vacuum. With $F(w)=\int_0^1 g(x)e^{iw(d+Tx)}dx$, the free-vacuum answer is

$$
 C_{\rm vac}=42|F(10)|^2+36|F(12)|^2+12|F(14)|^2.
$$

## Keeping all coherences

In a low multiplet of dimension $D=n^2$, use the same reference oscillator frequency $f$ as the numerical launch. Its freely evolving coordinate is $u a+\bar u a^\dagger$ with

$$
 u(t)=\frac{\cos(nt)-i(f/n)\sin(nt)}{\sqrt{2f}}.
$$

Use a unit-norm traceless symmetric tensor of rank $l$. Its $l$ coordinates map a radial pair state with index $k+r$ to index $k$ in the rank-$l$ sector via $r$ reference annihilators. The time factor is $u^r\bar u^{l-r}$ and the real matrix element is

$$
 \binom lr\sqrt{\frac{l!(k+r)!}{k!}
                \frac{(D/2+l)_k}{(D/2)_{k+r}}}.
$$

Here $(b)_k$ is a rising factorial. For a direct derivation let $S^\dagger=\sum_a(a_a^\dagger)^2$. Contracting $r$ derivatives on $(S^\dagger)^{k+r}$ gives $2^r(k+r)!/k!$ times the remaining $k$ pairs and $r$ unpaired creators. Every derivative trace vanishes. The norm squared of $k$ pairs on the unnormalized tensor of $l$ creators is $4^k k!(D/2+l)_k l!$ by commuting the pair annihilator. Taking the ratio to the radial input norm and inserting the binomial gives the displayed map.

For each allowed triple $r$ of annihilator counts, apply the three maps to the input, including its spectator pump index, to get $v_r$. Store $\langle v_r,v_s\rangle$ in [odd_gram.csv](odd_gram.csv). The contribution of the channel is

$$
 B\left\|\sum_r v_r
     \int_0^1 g(x)e^{4iht}
     \prod_{n=1}^3 u_n(t)^{r_n}\bar u_n(t)^{l_n-r_n}\,dx\right\|^2,
 \qquad t=d+Tx .
$$

No further occupation or free-energy cutoff is used. Expanding the coordinate factors in exponentials labels each term by changes $(w,b)$ of physical free energy and number. After an initial measurement of $E$ keep cross terms with equal $w$. Measuring $(E,N)$ requires equal $(w,b)$. The orthogonal final projections commute with both quantities. Only channel 1234 allows two different $b$ for a common $w$, at $w=4$ where $1+2=3$.

## Numerical checks and replay

Run **python3 -IB odd.py** to check all tables using the standard library. [odd_source.py](odd_source.py) rebuilds the 840 Gram entries from the [earlier launch cache](../HDBLAST_UNMEASURED_20261229/launch.py) via **python3 -IB odd_source.py CACHE** with NumPy and SciPy. Each script accepts **--write** to regenerate its own tables. Keep the earlier studies beside this one.

* For the polynomial profile the centered transform has the convergent series $\sum_{j\ge0}(-z^2/16)^j/[j!(9/2)_j]$ at $z=wT$. The script checks the integrated maps against direct 18-point Gauss–Legendre time integration. For the second profile it checks a sum of shifted sinc functions against 256 time midpoints.
* At zero width, the four channels in table order reduce to expectations of $48R_1R_2R_3$, $2R_2^3$, $144R_2R_3^2/11$ and $12R_2$ with $R_n=\sum_a q_{na}^2$. This follows from uniform angular moments in each multiplet. Five delays are checked against the [independently computed free moments](../HDBLAST_UNMEASURED_20261229/kick_moments.csv). For smooth polynomial gates the 2444 term is also checked directly against the [level-two covariance](../HDBLAST_PROBE_20261229/moments.csv), including the commutator.
* [odd_harmonics.csv](odd_harmonics.csv) stores $C=z_0+2\mathrm{Re}\sum_{k>0}z_k e^{ikd}$. To bound extrema use linear interpolation on 512 equal intervals of spacing $\Delta$. The allowance is $\Delta^2\sum_{k\ne0} k^2|z_k|/8$ including both signs of frequency. Apply the same formula to the derivative using coefficients $ikz_k$.
* [odd_timing.py](odd_timing.py) varies $T$ continuously. Write the response as $\sum_{wj} K_{wj}\overline{F(w)}F(j)$. For interpolation of the duration derivative use 128 intervals and the third derivative bound $\sum |K_{wj}|L_{wj}^3$. The phase slope of each double integral is bounded by $L_{wj}=\max(|w|,|j|,|w-j|)$ at fixed onset or $(|w|+|j|)/2$ at fixed midpoint. Use monotonicity and bisection for the vacuum crossings. [odd_plot.csv](odd_plot.csv) provides both curves and free vacuum at duration spacing 0.001.

The interpolation estimates assume exact numerical inputs and arithmetic. They omit roundoff, errors in the launch, backreaction during the gate and changes in the launch from adding more oscillators. Additional harmonic levels also change the selection rule for parity. The calculations concern the weak limit on these four levels only.

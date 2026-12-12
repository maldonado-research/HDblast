# Before the wave reaches one hundredth of the previous test density

This local check uses the two [Cloud 5](https://doi.org/10.5281/zenodo.25134675) passive-current histories, each at 8,192 and 16,384 launch steps. We move the reference crossing from $10^{-25}$ to $10^{-27}$ in wave density. For **all four interpolants**, throughout the 3,200 early time units ending at this earlier crossing, the projected conformal electric amplitude exceeds 0.8995 and the wave plus inherited reservoir energy is below 7.609 in the normalization below.

The bounds apply to these specified cubic curves. They do not enclose the error in the original shell dynamics. A self-consistent current could change the field before either crossing. No particle count or thermal equilibrium follows from these bounds alone.

## Units and projection

Keep harmonic $n=3$, coupling label $K=1000$, initial classical wave density $10^{-60}$ and passive coefficient $\nu=320000$. In dimensionless shell time $t$ locate the crossings by

$$
r_{\rm wave}=\frac{|X|^2+|Y|^2}{2a^4},\qquad
r_{\rm wave}(t_*)=10^{-27},\qquad r_{\rm wave}(t_{\rm late})=10^{-25}.
$$

The wave excludes the reservoir. Use $L=50\times10^{-6}/(1.973269804\times10^{-16})$ GeV$^{-1}$, $M_4=2.435\times10^{18}$ GeV, $q=.303$, $m=.000511$ GeV. Define

$$
\epsilon=2\times10^{-27},\quad E_*=\sqrt{6\epsilon}\,M_4/L,\quad
\Omega=\sqrt{qE_*},\quad \lambda=\Omega L,\quad \mu=m/\Omega,\quad s=\lambda(t-t_*).
$$

Thus $E_*\simeq1.0527\times10^{-6}$ GeV$^2$, one tenth of the previous electric scale. The early frequency is smaller by $\sqrt{10}$. Comparing fourth powers gives $143106010.82<\lambda<143106010.83$ and $.90478743<\mu<.90478744$. Subscript $*$ refers to the earlier crossing. Take

$$
\alpha=a/a_*,\quad d=a_*^2\sqrt\epsilon,\quad x=X/d,\quad y=Y/d,\quad
p=Y_*/|Y_*|,\quad v=p\cdot y,\quad db/ds=v/\alpha.
$$

The projected physical field in units of $E_*$ is $v/\alpha^2$. Here $b$ denotes a potential increment, with arbitrary additive constant. The normalized energy is
$W+Z=(|x|^2+|y|^2)/2+Z_{\rm raw}/d^2$,
where $Z_{\rm raw}$ is the previous solver's cumulative conformal drain. This is physical energy density times $\alpha^4/E_*^2$.

## Bounds on $-3200\le s\le0$

| Quantity | Required envelope | Verified tighter envelope |
|---|---:|---:|
| $\lvert\alpha-1\rvert$ | $\le10^{-6}$ | $<3.04\times10^{-7}$ |
| $v$ | $[.85,1.01]$ | $(.8995,1)$ |
| $\lvert dv/db\rvert$ | $\le6\times10^{-5}$ | $<3.344\times10^{-5}$ |
| $\lvert d\alpha/db\rvert$ | $\le2\times10^{-9}$ | $<1.055\times10^{-10}$ |
| $W+Z$ | $\le9$ | $<7.609$ |

The last row applies at both endpoints and everywhere in between. No extension of this table to the later crossing is assumed.

## Distance to the previous threshold

The following times are rounded for display. Each gap uses the early clock $\Delta s=\lambda(t_{\rm late}-t_*)$.

| Pulse | Steps | $t_*$ | $t_{\rm late}$ | $\Delta s$ |
|---:|---:|---:|---:|---:|
| 0 | 8,192 | .005130272577 | .005635692390 | 72,328.6133 |
| 0 | 16,384 | .005130272475 | .005635692272 | 72,328.6109 |
| 1 | 8,192 | .005125942761 | .005632532828 | 72,496.0836 |
| 1 | 16,384 | .005125942895 | .005632532975 | 72,496.0855 |

The [checker](early.py) verifies $72328.61<\Delta s<72328.62$ for pulse 0 and $72496.08<\Delta s<72496.09$ for pulse 1. With $\hbar=6.582119569\times10^{-25}$ GeV s, the elapsed proper time $L\hbar(t_{\rm late}-t_*)$ is between $8.429\times10^{-17}$ and $8.450\times10^{-17}$ seconds. These are durations within the model. The closeness of the two resolutions is a numerical diagnostic.

## What the certificate covers

The [knot data](early.json) include the entire span between the two crossing brackets and the preceding window. For each launch the reconstruction selects the first sampled upcrossing of each threshold. At each knot, the six values $(a,X_1,X_2,Y_1,Y_2,Z_{\rm raw})$ and their $t$ derivatives come from the numerical state and its equations. The checker treats the stored binary64 values as exact rationals. Between knots, each component is a cubic Hermite polynomial in $t$.

On any closed subinterval $[l,r]$ of a single piece, put $h=r-l$. The Bernstein coefficients of the restricted cubic $g$ and its derivative are

$$
c=\big(g(l),g(l)+hg'(l)/3,g(r)-hg'(r)/3,g(r)\big),
\qquad c'_i=3(c_{i+1}-c_i)/h .
$$

Each curve lies between its coefficient extrema because the basis functions are nonnegative and sum to one. The checker verifies positive components, decreasing radius and increasing wave components and reservoir on every stored piece. Thus both crossing brackets contain unique roots and the wave density cannot recross in between. The proof makes no claim about unsaved times before the first retained knot.

Sixty rational bisections enclose each root. With $t_*\in[t_-,t_+]$ use the covering interval $[t_- -3200/143106010.82,t_+]$. Restrict every intersecting cubic to this interval. Bound the crossing values separately on $[t_-,t_+]$. For $P=Y\cdot Y_*>0$ use

$$
v^2=\frac{P^2}{|Y_*|^2 d^2},\qquad
\frac{dv}{db}=\frac{\alpha}{\lambda}\frac{(dY/dt)\cdot Y_*}{P},\qquad
\frac{d\alpha}{db}=\frac{\alpha}{\lambda v}\frac{da/dt}{a_*}.
$$

Use lower and upper bounds on each positive factor, sum the absolute contributions in derivative numerators, and round square roots outwards to multiples of $10^{-20}$ by integer square root. All stated inequalities are checked on fractions. The decimal summaries in the JSON are for display.

Run `python -I -B early.py` for a standard-library check of the stored data. To repeat the numerical reconstruction, pass the prepared Cloud 5 root as the only argument. The replay uses the original dependencies and checks the knots for numerical agreement, then repeats the rational proof on the regenerated knots. The comparison tolerance does not enter either proof.

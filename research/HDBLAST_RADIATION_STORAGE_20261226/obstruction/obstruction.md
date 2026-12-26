# Why a passive store cannot exactly steer a compact band

[Signed feed calculation](obstruction.py) · [Rational checks](witness.py) · [Original source law](https://github.com/maldonado-research/HDblast/blob/51890fdc18f671948c4cdb77b6b7420decdec0b4/research/HDBLAST_CAUSAL_STEERING_20261226/source.md) · [Original commands](https://github.com/maldonado-research/HDblast/blob/51890fdc18f671948c4cdb77b6b7420decdec0b4/research/HDBLAST_CAUSAL_STEERING_20261226/phase.md)

Once a fixed direction has received energy, an exponentially leaking store keeps radiating in that direction for every finite later time. A steering command can demand zero radiation there before this residual has decayed. The conflict persists even if the source has unlimited feeding power. It concerns the prescribed angular output. A different angular distribution can still deliver the required total power.

## A necessary condition and a bound for approximate tracking

Let $q=\sin^3\theta$, let $s$ denote emitter proper time and let $F_i(s,q)$ be the escaping power density from branch $i$ per unit emitter area and per unit $dq$. The branch stores $T_i F_i$ with fixed residence time $T_i\ge T>0$. Energy enters at rate $P_i\ge0$. In the passive model the only exit is radiation at the same angle. There is no deflection, cancellation by coherent amplitudes, or freely adjustable outcoupling. Then
$$
 T_i\partial_s F_i=P_i-F_i,\qquad F=\sum_i F_i,\qquad
 F+T\partial_s F=\sum_i\left[(1-T/T_i)F_i+(T/T_i)P_i\right]\ge0 .
$$
Consequently $F(s,q)\ge e^{-(s-t)/T}F(t,q)$ for $s>t$. Positive power on any angular interval cannot disappear altogether in finite time. All four steered targets below have an advancing lower edge that vacates a region of positive power. Exact tracking therefore fails at **every** positive minimum lifetime. The argument also works with angular measures by integrating over a fixed set. A prompt branch or a delay with finite support would require a different test.

For a passive approximation keep the same total $J(s)=\int F(s,q)\,dq>0$. Write $\nu_s$ for the normalized angular output and $\rho_s$ for the normalized target. Define $d_s=\sup_B|\nu_s(B)-\rho_s(B)|$, the total variation distance. If $B$ lies outside the later target support and $p_B=\rho_t(B)$, then
$$
 d_s\ge \nu_s(B)\ge L(p_B-d_t),\qquad
 \max(d_s,d_t)\ge\frac{L p_B}{1+L},\qquad
 L=e^{-(s-t)/T}J(t)/J(s).
$$
This constrains at least one of two source ages. It does not by itself lower-bound any receiver observable.

## How much energy would need another exit?

Suppose a sink $R_i\ge0$ is allowed at each angle by replacing $P_i$ with $P_i-R_i$. For a specified nonnegative target $F$ the total removal rate obeys
$$
 \sum_i\int R_i\,dq \ \ge\ \int[-F-T\partial_s F]_+\,dq \ \equiv\ J(s)\,\mathcal D_T(s).
$$
Here $[x]_+=\max(x,0)$. This follows from $T/T_i\le1$. The bound is exact for a single branch of lifetime $T$ if arbitrary feeding and removal are allowed. Choose the input and sink as the positive and negative parts of $F+T\partial_s F$, starting with the required initial inventory. A specified split among lifetimes or a finite input ceiling can impose stronger constraints. The sink is a power transfer. Its energy, entropy and momentum would have to be accounted for if it were physically implemented.

### Reduction to a single root

For the original tapered profile, use $q=\ell(s)+f(s)G(u)$, where $u$ is uniform in $[0,1]$ and
$$
 G(u)=u+\frac{u^{1/3}+1-(1-u)^{1/3}}{8},\qquad
 \ell=10^{-8}+[a(2-a)]^{3/2},\qquad F=\frac{J}{fG'(u)}.
$$
This vanishes continuously at both ends, so moving the support adds no delta functions. Set $j=J'/J$, $p=f'/f$, $C=1+Tj$. On the half nearest the lower edge take $v=u$, $r=\ell'/f$. On the other half take $v=1-u$, $r=-\ell'/f-5p/4$, using $G(1-u)=5/4-G(u)$. On either half, differentiating **at fixed physical angle** gives $\partial_s v=-(r+pG(v))/G'(v)$. The signed feed integrated from that edge to the fixed angle and divided by $J$ is
$$
 M(v)=Cv-T\frac{r+pG(v)}{G'(v)},\qquad 0<v\le1/2 .
$$
The derivative with respect to $v$ is
$$
 M'=C-Tp-TH(r+pG),\qquad H=-G''/(G')^2>0\quad(0<v<1/2).
$$
For $0<T\le0.04$ and $0<s\le0.80$, the inherited source law gives $0<p<3.84$ and $j\ge-2.56$, hence $C>3Tp$. Indeed, with launch fraction $w$, $p=w(3g/2-4\Sigma)$ and $j=w'/w+w(16\Sigma-g)$. At zero age the flux vanishes.

The sign of $M'$ changes where $r=R(v)=(C-Tp)/(TH)-pG$. This function increases strictly from zero to infinity since
$$
 \frac{R'}{G'}=\frac{C-Tp}{T}\left(\frac{G'''G'}{(G'')^2}-2\right)-p
 \ \ge\ \frac{C-Tp}{2T}-p>0.
$$
To verify the inequality, $G'=1+[v^{-2/3}+(1-v)^{-2/3}]/24$. The derivatives of the two powers have opposite signs. Squaring the sum of these signed derivatives gives at most the sum of their squares, and the corresponding single-power ratio $G'''G'/(G'')^2$ without the constant is $5/2$. The positive cross terms only increase the numerator.

Thus a half with $r\le0$ contributes zero. For $r>0$ exactly one root $v_*$ separates negative feed near the edge from positive feed in the interior. At most one edge has $r>0$. The exact answer is $\mathcal D_T=-M(v_*)$ at that edge, or zero if neither recedes. The unsteered band has $\ell'=0$ and $p>0$, so this obstruction vanishes for it. This does not certify the other material constraints.

The taper matters. For fixed $r>0$ as $T\to0$, let $x=v^{1/3}$. Then $G\sim x/8$, $G'\sim 1/(24x^2)$ and $H\sim16/x$. The root obeys $x_*\sim16Tr$ and the leading removal fraction is $\mathcal D_T\sim2048(Tr)^3$. The coefficient and power depend on the chosen edge shape.

## Two rigorous numerical witnesses

Use the wider B command, spacing 0.06, amplitude 0.004 and control relaxation 0.005. The symbol $T$ bounds the residence times and is independent of this relaxation. The following inequalities are strict lower bounds in parts per million.

| Minimum $T$ | Removal divided by $J$ at 0.6425 for exact tracking | Earlier age $t$ | Larger passive angular error at $t$ or 0.643 |
|---:|---:|---:|---:|
| 0.00010 | 136 ppm | 0.64270 | 45 ppm |
| 0.00016 | 431 ppm | 0.64252 | 144 ppm |

[The certificate](witness.py) works with rational arithmetic. Only the first copy of B contributes at these ages and it is on the rising ramp. Expanding $\sin^4$ into harmonics gives the relaxed response for elapsed time $d=s-0.58$. For each cosine of frequency $\omega$ the convolution is $(\cos\omega d+k\sin\omega d-e^{-d/0.005})/(1+k^2)$ with $k=0.005\omega$. The script uses $3.141592653589793<\pi<3.141592653589794$, Taylor bounds for sine and cosine through degree 29, and a positive exponential series through degree 40 with twice the next term bounding the tail for arguments below 13. Square roots and cube roots are bounded by powering rational endpoints.

At age 0.6425, $r>44.43$, $p>3$ and $j<0$. Evaluating $-M$ at $v=0.060^3$ and $0.083^3$ respectively suffices for the two removal bounds. For the distance bounds take $B$ below the later lower edge. At ages separated by $3T$ the previous mass there exceeds 0.00095 or 0.00304 respectively. The power is decreasing, so $L\ge e^{-3}$.

## Integrated removal for the original commands

All entries below are fractions of emitted energy, $\int J\mathcal D_T ds/\int J ds$ over $0.52\le s\le0.80$. These are numerical estimates for a single lifetime, and lower-bound estimates for mixtures with that minimum lifetime. They include times beyond the labels reaching the published closing exposure. They compare the original target profiles, with no modification of their width.

| $T$ | A | B | Short A | Short B |
|---:|---:|---:|---:|---:|
| 0.00010 | 0.000008150 | 0.000015904 | 0.000035216 | 0.000038957 |
| 0.00016 | 0.000028504 | 0.000052913 | 0.00011043 | 0.00012174 |
| 0.00125 | 0.0020242 | 0.0029415 | 0.0052135 | 0.0055641 |
| 0.00500 | 0.016207 | 0.021256 | 0.036233 | 0.037938 |
| 0.02000 | 0.095601 | 0.11818 | 0.19674 | 0.20370 |

Run **python3 -IB witness.py** and **python3 -IB obstruction.py**. The numerical script uses 48 bisections in the cube root of the quantile, Simpson integration with 2,240 and 4,480 time steps, direct quadrature of the negative angular feed at selected ages, and a separate finite difference of the angular cumulative power at fixed cutoffs. The largest relative change in the integrated fractions on time refinement was below $1.3\times10^{-6}$. Peak values and distance bounds printed by the scan are sampled estimates. Only the inequalities in the certificate carry rational enclosures. The shorter commands use spacing 0.0237 and zero control relaxation. The assumption of fixed directions inside each store excludes angle-changing collisions and coherent wave interference.

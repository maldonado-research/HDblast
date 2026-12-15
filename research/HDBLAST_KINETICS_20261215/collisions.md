# How much energy can a first binary collision process?

For an empty massless daughter gas, an imposed source proportional to $n=\ln a$ first gives energy proportional to $n^2$. An uncorrelated two-body collision then processes energy proportional to **$n^5$**. This calculation counts the energy carried into a first collision. The [particle test](count.md) shows why the processed energy alone cannot establish an equilibrium temperature.

## Rate and normalization

Use natural units and field mass $m$. Let $a=1$ initially, $H=gmq$, $q_i=20$, $g=5.1\times10^{-7}$ and $\rho_0=K m^4$ with $K=N\beta/(8\pi^2)$, $N=160$ and $1.477<\beta<1.478$. Normalize comoving numbers by $\rho_0/m$, multiplying physical densities by $a^3$, and energies by $\rho_0$, multiplying by $a^4$.

Inject one massless lepton and one massless Higgs per source event. Their equal unprocessed counts per species are each denoted by $Y$. Assume homogeneous isotropic independent momenta, no quantum statistical factors in their scattering, and only interactions between an unprocessed lepton and an unprocessed Higgs. Let $\hat\sigma=m^2\sigma$ be the constant total cross section averaged over populated internal states. Count both products as processed, removing them from the incoming population. This definition excludes collisions with already processed particles. The massless invariant flux factor averages to $\int_{-1}^1(1-x)\,dx/2=1$. Thus each incoming particle has the same probability per e-fold of scattering, independent of momentum,

$$
 \lambda=k\hat\sigma Y,\qquad k=\frac{K}{gqa^3}.
$$

Indeed the physical partner density is $K m^3Y/a^3$. The species are distinct, so there is no symmetry factor of one half. Multiplying the common hazard by the **sum** of their energies counts the energy of both incoming particles once. Elastic scattering need not equilibrate them.

Take a prescribed pair source $S$ per e-fold and prescribed total injected power $J_+$. Write $U$ for unprocessed energy and $B$ for processed energy. Allow inverse power $J_-$ paid only by the processed sector. With empty initial values use

$$
 Y'=S-k\hat\sigma Y^2,\quad U'=J_+-\lambda U,\quad
 B'=\lambda U-J_-,\quad V=B+U .
$$

The forward-only control has $J_-=0$. A separate rate model may impose $aT=t_c B^{1/4}$ and use the inverse rates at that temperature. Then $0.54<t_c<0.541$ for $t_c^4=90N\beta/(106.75\cdot24\pi^4)$. This closure assumes rapid internal equilibration after processing.

## Leading coefficient

Assume $V=Cn^2+o(n^2)$, $S=2Dn+o(n)$ and $0\le J_-\le0.24B$ near the start, with $q$ continuous. Then $Y=Dn^2+o(n^2)$, $\lambda\sim k_i\hat\sigma D n^2$ and $0\le B\le\int_0^n\lambda V\,du=O(n^5)$. Hence at fixed positive $\hat\sigma$,

$$
 B\sim\frac{k_iDC}{5}\hat\sigma n^5,\qquad
 \frac BV\sim\frac{k_iD}{5}\hat\sigma n^3 .
$$

Under the extra temperature closure $T\propto n^{5/4}$, so a bound proportional to $1/T$ is no longer integrable at zero. The direct projected collision bound independent of temperature in the delayed calculation still applies.

The split shell source in HDblast's overlap study gives a calibration. At the initial injection momentum $p_*=\kappa/2$, let $\mu=0.01$, $\kappa=\sqrt{1-4\mu^2}$, $h_j^*=\sqrt{p_*^2+\mu^2r_j^2}$, $\eta=10^{-4}$ and $s_i$ the initial normal jump probability. The leading occupations on swept shells are $s_i I$. The diagonal rate is $\eta\mu^2r_j^2/h_j^*$ and the energy weight is $h_j^*$. Thus

$$
 C=\frac{\kappa^3s_i\eta\mu^2}{N\beta gq_i}\sum_j r_j^2,\qquad
 D=C\frac{\sum_j r_j^2/h_j^*}{\sum_j r_j^2}.
$$

For the reference mass spread $10^{-4}$ these give $C\simeq0.000663201231$, $D\simeq0.001326402462$, $k_iD\simeq389.31333$ and $k_iDC/5\simeq0.05163862$. The source fixes moments only. In a coherent gas an emission spectrum realizing both moments and the required kinematics would have to be supplied separately.

## Count envelope through the first 0.01 e-fold

The following bounds apply for $0<n\le0.01$ with $20/a^2\le q\le20/a^{3/2}$. Use the overlap study's normal jump, split kinetic stress, grid with spread at most $0.1$, and finite upper cutoff $y_{\max}\ge e^{0.01}$ or its continuum limit. The [initial energy estimate](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/initial_bound.md) supplies
$0.00060n^2<V<0.00072n^2$, independent of how much is still unprocessed, provided $0\le B\le V$ and only the thermal part drives inverse rates. In what follows these and the stated source bounds can also be taken as inputs for a formal prescribed-source comparison.

Let $F$ be the normal occupation, $A$ the gain and $R$ the total positive rate matrix per block. Trace includes all three blocks. A **conditional** counting convention for the physical downward jumps is

$$
 S_\downarrow=\frac1{gq}\int \operatorname{tr}[(R-A)F]\,dC,\qquad
 dC=\frac{2\kappa^3 y^2}{N\beta}dy.
$$

It applies if the loss jumps are linear annihilation operators with Gram matrix $R-A$ and one counts one event per lost particle. Indeed the expected sum of squared jump amplitudes is then the displayed trace in the same normal ordering as $F$. The spin and antiparticle weights are already in $dC$. This is a count, without the extra factor $ah_j$ in a comoving energy integral. The covariance alone does not specify the physical products of an event. The same upper bound applies to any positive downward operator $\preceq R$.

Because $0\preceq R-A\preceq R$ and $F\succeq0$, we have $S_\downarrow\le S_R$, defined by substituting $R$ for $R-A$. Put $w=\eta\mu^2\sum_j r_j^2$. Then

$$
 S_R=\frac{P_0}{a}\int y^2\frac{\operatorname{tr}(RF)}{w}\,dy,\quad
 P_0=\frac{2\kappa^3aw}{N\beta gq}\in(0.00132,0.00138).
$$

On swept shells $1\le y\le a$ we have $0.494<h_j<0.501$, $0.916I\preceq F\preceq I$ and $n\le\int_1^a y^2dy\le1.031n$. Elsewhere $h_j\ge0.0095$ and the unswept estimate gives $\int_{\rm unswept} y^2\|F\|\,dy\le5.7\cdot2.6n(0.00072n^2)^{3/4}$ using the maximum block norm and the common gain envelope. This includes $y<1$. Since $\operatorname{tr}R=\sum_j\eta\mu^2r_j^2/h_j$,

$$
 \frac{S_\downarrow}n\le\frac{S_R}n
 <0.00138\left(\frac{1.031}{0.494}+
 \frac{5.7\cdot2.6\cdot 5\times10^{-6}}{0.0095}\right)<0.00290 .
$$

Thus any model in this class assigning at most two daughters per downward event emits at most $2\int_0^n S_R\,du<0.00290n^2$ daughters in total. At $n=0.01$ this is below $2.90\times10^{-7}$. Inverse events can remove particles. Additional multiplication, fragmentation or an initial population can change the count. See [the counting test](count.md) for implications.

For the two specific sources $S_R$ and $S_\downarrow$ a lower bound also holds. On swept shells the Fermi factors satisfy $f_j\le\exp(-0.494/0.0089)<0.001$ by the initial upper temperature bound. Thus $\operatorname{tr}(R-A)=\sum_j(1-f_j)\gamma_j\ge0.999\operatorname{tr}R$, with $\gamma_j=\eta\mu^2r_j^2/h_j$. Positivity and the lower floor on $F$ give

$$
 S_R/n\ge S_\downarrow/n>
 0.00132\cdot0.916\cdot0.999\cdot0.99/0.501>0.00238 .
$$

This last lower bound requires the prescribed rate and one daughter of each species per event. The upper count test requires neither of those lower assumptions.

## Finite control for a constant cross section

Use $0.00238n\le S\le0.00290n$ and the two energy bounds above. For the thermal inverse term the positive envelope in the initial energy estimate gives $J_-\le0.24B$. To see the extra factor of $B^{1/4}$, take $x=\kappa y/(2c)$, $z=0.0095a/c$, $c=aT$. Replace $\sqrt{x^2+z^2}$ in the exponent by the lower bound $\sqrt3\,x/2+z/2$. Compared with the massless estimate $2.6B^{3/4}$, the integral costs a factor $(2/\sqrt3)^3<1.54$ and gains $e^{-z/2}\le2/(ez)$. Thus

$$
 J_-\le0.00138\cdot2.6\cdot1.54
 \frac{2\cdot0.541}{2.7\cdot0.0095}B<0.24B
$$

for $B>0$, with zero inverse power at $B=0$. Since $288000<k<295000$ and $Y\le0.00145n^2$, we have $\lambda\le428\hat\sigma n^2$. Integrating $Y'+\lambda Y=S$ gives $Y\ge0.00119 n^2 e^{-428\hat\sigma n^3/3}$. Insert this into $\lambda$ and use $B'+(\lambda+0.24)B\ge\lambda V$. At time $u$ the exponential in the source lower bound combines with the propagation factor through $n$ to cost at most $428\hat\sigma n^3/3+0.24n$ in the exponent. The result is

$$
 0.04104\,\hat\sigma n^5 e^{-428\hat\sigma n^3/3-0.24n}
 \le B(n)\le 0.061632\,\hat\sigma n^5 .
$$

One may replace $\hat\sigma$ on the left by **any** $s\in[0,\hat\sigma]$. Indeed $Z=\hat\sigma Y$ obeys $Z'\ge0.00238sn-295000Z^2$. A subsolution is $Z_0=0.00119s n^2 e^{-428s n^3/3}$ since $295000Z_0\le428sn^2$. Hence $\lambda\ge288000Z_0\ge\lambda_0=342sn^2e^{-428sn^3/3}$. Since $V-B\ge0$, $B'+(\lambda_0+0.24)B\ge\lambda_0 V$. The same integral bound follows using $\lambda_0$ throughout.

For comparison with the delayed calculation, the following **formal** levels at $n=0.01$ use $e^{-x}\ge1-x$ and the imposed temperature relation. Each row specifies a sufficient minimum cross section for an energy level within the assumed equations.

| Minimum $m^2\sigma$ | Lower bound on $B$ | $aT$ exceeds |
|---:|---:|---:|
| 2000 | $5.84628\times10^{-9}$ | 0.00467 |
| 50 | $2.03243\times10^{-10}$ | 0.00199 |
| 0.5 | $2.04692\times10^{-12}$ | 0.000630 |
| 0.005 | $2.04707\times10^{-14}$ | 0.000199 |
| 0.000005 | $2.04707\times10^{-17}$ | 0.0000354 |

## Where the control stops

A classical constant cross section can be varied formally. The large values in the table have no demonstrated quantum realization. The earlier independent-width free-streaming calculation at $\eta=10^{-4}$ reached local unit Higgs and lepton occupation near $n=0.000252628$ and $0.000437645$. At those times even $\hat\sigma=2000$ gives $B/V<3.32\times10^{-6}$ and $1.73\times10^{-5}$ respectively in this moment control. Its integrated single-particle hazard is below $4.61\times10^{-6}$ and $2.40\times10^{-5}$. The reference times are comparisons from a different source. They illustrate why dilution cannot simply be assumed through $0.01$. The control does not include Bose stimulation, Pauli blocking, correlated partners, soft enhancements of scattering, production duration or a cascade. A collision tag does not establish thermalization or change particle number.

Run **python3 -I -B collisions.py** for the exact rational comparisons given the prescribed source envelopes. The final sample uses floating-point arithmetic to illustrate the onset coefficients. Input derivations are in the HDblast overlap study's initial energy and delayed bath notes and the plasma study's free daughter spectrum.

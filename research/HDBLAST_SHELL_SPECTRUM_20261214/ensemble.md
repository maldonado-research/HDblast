# What survives averaging over launches?

A wavefront from one controlled pulse can be too faint to locate. A different question is what a population of such pulses would leave in the angular covariance. On a round shell with the prescribed tensor sources, random positions and orientations give a simple spectrum. Two independent temporal responses also give a test of the mixture of mirror sources. The test needs both curl sectors and access to the same realization at several times.

The calculations describe a perturbation of a closed shell. They assume a weak externally imposed transverse traceless (TT) stress, quiet incoming data, a spherical background and no other tensor source. The spherically symmetric background has no such linear tensor perturbation by itself. Neither the number of launches nor their orientation statistics follow from the background equations.

## 1. The coefficient of one launch

Use real orthonormal TT harmonics $T_{n\sigma j}$ on the **unit** three-sphere of volume $V=2\pi^2$, with $n=\ell+1\ge3$. The physical curl is $K$, with eigenvalue $\sigma n/a$ on a slice of radius $a$ for $\sigma=\pm1$. The multiplicity per sign is $d=n^2-4$, with $1\le j\le d$. Real bases exist because curl preserves real fields and is self-adjoint. Our metric convention is $\delta g_{ij}=2a^2 H_{ij}$. All spectra below are for $H$. A dimensionless spatial metric perturbation $h=2H$ has four times the power.

Take the [compact source](../HDBLAST_COMPACT_PULSE_20261214/source.md) with the [matched powers](../HDBLAST_FRONT_DETECTION_20261214/design.md) $(p,m)$. The unit trace-free tensor $P$ at the launch center $o$ is a rotated copy of $\operatorname{diag}(0,1,-1)/\sqrt2$. Define

$$
 z_{n\sigma j}=T_{n\sigma j}(o):P,\qquad
 w_n=\frac{A_p(n\rho)}{A_p(\rho)},\qquad A_p(x)=2^p p!\,\frac{j_{p+1}(x)}{x^{p+1}},\qquad
 D_n=\frac{w_n n(n^2-1)}{2}.
$$

Here $j_{p+1}$ is a spherical Bessel function and $\rho=2/235$ in the worked examples. The factor $w_n$ is the multiplier of the compact seed. On a TT harmonic the Cotton–York linearization $C$ equals $K(K^2-a^{-2})/2$. The two channels are $C$ and $KC$ acting on the same spatial seed. Introduce a relative sign $s=\pm1$ on the second channel. In the model's unit anti-de Sitter length, the [angular reduction](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md) gives the applied stress coefficient

$$
 \Pi_{n\sigma j}=Q D_n z_{n\sigma j}
 \left(\sigma\frac{f_m}{a^6}+s n\frac{f_{m+1}}{a^7}\right),
 \qquad f_k=W(\tau)\frac{\tau_+^k}{k!}.
$$

The proper time $\tau$ starts at this launch and $W$ is the common cutoff. It equals one through .012 and vanishes from .024. The inverse powers of $a$ include the proper-volume delta and the respective numbers of spatial derivatives. They stay fixed when $m$ changes.

Let $\mathcal L_n$ be the [retarded scalar response](../HDBLAST_ANGULAR_RESOLUTION_20261214/waves.md) at shifted degree $n$, including the factor 3 in the junction condition. Define the two real traces

$$
 A(t)=\mathcal L_n[f_m/a^6](t),\qquad
 B(t)=n\,\mathcal L_n[f_{m+1}/a^7](t).
$$

These depend on degree, background, launch time and temporal profile. The function $A(t)$ is distinct from the Bessel factor $A_p(x)$. The same radial operator acts on both curl signs. Linearity gives

$$
 H_{n\sigma j}(t)=Q D_n z_{n\sigma j}\,[\sigma A(t)+s B(t)] .
$$

A spatial reflection interchanges the curl signs. It changes the sign of $C$ and leaves $KC$ unchanged. Up to an overall sign the mirror source therefore has $s$ replaced by $-s$. The overall sign can be absorbed by a proper rotation taking $P$ to $-P$. Random **proper** rotations alone do not interchange these source types. The source label $s$ can be chosen separately from the reflection parameter $R$ in the earlier background evolution.

## 2. Isotropic covariance and power normalization

Draw centers independently and uniformly in unit angular volume and orientations independently with Haar measure on $SO(3)$ in the local frame. Condition on fixed amplitudes, launch times and type labels independent of those draws. At a fixed center the trace-free symmetric fiber is an irreducible real spin-two representation of dimension five. Thus $\mathbb E P=0$ and the second moment of $P$ is proportional to the identity on this fiber. Its trace is one, so

$$
 \mathbb E[P_{ab}P_{cd}\mid o]=
 \frac15\left[\frac{\delta_{ac}\delta_{bd}+\delta_{ad}\delta_{bc}}{2}
                    -\frac{\delta_{ab}\delta_{cd}}3\right].
$$

Averaging also over $o$ and using harmonic orthonormality gives, with multi-index $\alpha=(n,\sigma,j)$,

$$
 \mathbb E z_\alpha=0,\qquad
 \mathbb E[z_\alpha z_\beta]=\frac{\delta_{\alpha\beta}}{5V}.
$$

For each individual seed the [addition theorem](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md#2-angular-projection-and-its-sign) gives $\sum_j z_{n\sigma j}^2=d/(5V)$ **exactly**. Modes of one seed can be strongly dependent despite the diagonal second moment.

For a cohort with the same traces $A,B$ and cap, define the total squared strength and mirror imbalance

$$
 W_Q=\sum_i Q_i^2>0,\qquad \xi=\frac{\sum_i s_i Q_i^2}{W_Q},\qquad
 k=\frac{D_n^2 W_Q}{5V}.
$$

Here $i$ labels independent launches. The weighting by $Q_i^2$ follows by averaging the field product, since different launches have zero cross expectation. Write $C_\sigma(t,u)$ for the covariance of one harmonic coefficient with itself at two clocks. Then

$$
 C_\sigma(t,u)=k\left[A(t)A(u)+B(t)B(u)
 +\sigma\xi\{A(t)B(u)+B(t)A(u)\}\right].
$$

At equal clocks, the contribution of this degree and sign to the mean squared perturbation averaged over the sphere is

$$
 \boxed{\mathcal P_{n\sigma}(t)=\frac dV C_\sigma(t,t)
 =\frac{d D_n^2 W_Q}{5 V^2}
 \left[A(t)^2+B(t)^2+2\sigma\xi A(t)B(t)\right].}
$$

Indeed the spatial integral is the sum of squared orthonormal coefficients, so averaging it requires one more division by $V$. For a single launch the degree sum is independent of its actual center and orientation. The numerical arrays in [modes.py](modes.py) include $QD_n$ in both columns of the response. Their last factor $d/(5V^2)$ gives the two displayed powers for a single $s=+1$ source. These discrete contributions sum to $\mathbb E\langle H:H\rangle$ over both signs and all degrees where the series converges. They are neither a probability density per logarithmic interval nor a gravitational-wave energy density.

When the denominator is positive, the signed fraction is

$$
 \chi_n(t)=\frac{\mathcal P_{n+}-\mathcal P_{n-}}{\mathcal P_{n+}+\mathcal P_{n-}}
          =\xi\,\frac{2A(t)B(t)}{A(t)^2+B(t)^2},\qquad |\chi_n(t)|\le|\xi|.
$$

A parity-balanced population has zero mean difference even when one source has a large imbalance. A single channel also gives zero. For nonzero $\xi$ equality in magnitude requires $|A|=|B|$. At a node of either response the fraction can vanish, and changing propagation can reverse its sign without changing the population. For fixed $n$ and $D_n\ne0$, the initial response to the first drive is $3a_*^{-6}\tau^{m+1}/(m+1)!+O(\tau^{m+2})$ at a smooth launch of radius $a_*$. The second has an extra factor $n\tau/[a_*(m+2)]$ to leading order. These follow by integrating the junction term once with quiet data. Thus $\chi_n=2\xi n\tau/[a_*(m+2)]+O(\tau^2)$ near onset at fixed degree. This expansion has no asserted uniformity as $n$ grows.

## 3. A transfer-independent test using several clocks

For a given degree assemble the clock vectors $A,B$ as columns of $U$. Now $C_\sigma$ denotes the entire matrix of clock covariances. Set

$$
 J=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 S=\tfrac12(C_++C_-)=kUU^T,\qquad
 D=\tfrac12(C_+-C_-)=k\xi UJU^T.
$$

Here $D$ is a matrix, distinct from the scalar cap coefficient $D_n$. Assume $k>0$ and that the two columns of $U$ are linearly independent on these clocks. On the range of $S$, the generalized eigenvalues of $Dv=\lambda Sv$ are exactly **$+|\xi|$ and $-|\xi|$**. To see this, the map $v\mapsto U^Tv$ is a bijection from that range onto $\mathbb R^2$. The quotient $v^TDv/(v^TSv)$ becomes the Rayleigh quotient of $\xi J$ there. In particular, for two clocks,

$$
 \boxed{\displaystyle -\frac{\det D}{\det S}=\xi^2,\qquad
 \det C_+=\det C_-=(1-\xi^2)\det S .}
$$

For more clocks, $\operatorname{rank} S=2$ and $D S^\dagger D=\xi^2 S$, with $\dagger$ the Moore–Penrose inverse, by $U^T S^\dagger U=I_2/k$. A pure single handedness yields a rank-one covariance in each sector. These are necessary consistency conditions, and common invertible linear mixing of the clocks leaves the generalized eigenvalues unchanged. The same reasoning works for a pair of linear readouts such as the value and conformal time derivative at one clock if the two resulting columns are independent.

The spectrum of the matrix pair determines the **magnitude** of the imbalance. Replacing $B$ by $-B$ and $\xi$ by $-\xi$ preserves the covariances. If $U$ has rank one, there is only one quotient value and it can be zero for a wholly one-sided population. If $S$ is nearly singular, additive measurement or numerical error can spoil the inference. Changing the transfer separately for the two signs also breaks the cancellation. An excess of one curl sector would require testing a source explanation as well as a propagation explanation.

### Mixed launch times and backgrounds

For uncorrelated cohorts with different $U_c$, add the matrices of each cohort, including its own strengths and cap factor. Background variation can also be interpreted as an average over alternative geometries. Superposing different geometries as linear field solutions on one shell is unjustified. If all $|\xi_c|\le b$, then

$$
 -b S\preceq D\preceq b S.
$$

Here $\preceq$ orders real symmetric matrices by positive semidefiniteness of the difference. For each cohort the bound follows from $2|xy|\le x^2+y^2$ applied to its two projected traces. Summing preserves the inequality. The largest absolute generalized eigenvalue therefore gives a lower bound on the greatest cohort imbalance. The equalities in the single-cohort test can fail. Oppositely signed contributions can even cancel at every clock. Covariances between launches, correlated source positions, or an orientation distribution tied to the population labels require a new averaging calculation.

## 4. Sampling a finite number of launches

One realization contains all the degeneracy indices of a shell mode in this ideal experiment. Define $\widehat C_\sigma=d^{-1}\sum_j H_{n\sigma j}H_{n\sigma j}^T$ for clock vectors of coefficients, at fixed $n,\sigma$. The summands need not be independent. For launch $i$ put

$$
 u_i=\sqrt{5V/d}\,(z_{n\sigma j}^{(i)})_{j=1}^d,\quad
 a_i=\frac{Q_i D_{n,i}}{\sqrt{5V}}(\sigma A_i+s_i B_i),\quad
 Y=\sum_i a_i u_i^T.
$$

The symbol $a_i$ here denotes a vector of amplitudes. The independent random vectors $u_i$ have unit norm, zero mean and covariance $I_d/d$. Hence $\widehat C_\sigma=YY^T$ and $C_\sigma=\sum_i a_i a_i^T$. For distinct launches the dot product $u_i^Tu_j$ has zero mean and second moment $1/d$. Dot products on distinct unordered pairs are uncorrelated, even if the pairs share one index, as conditioning on that common vector shows.

For any deterministic real projection $v$, set $c_i=v^T a_i$. The diagonal terms are fixed, leaving only the unordered pairs in the variance. Thus

$$
 \operatorname{Var}(v^T\widehat C_\sigma v)
 =\frac{4}{d}\sum_{i<j}c_i^2c_j^2
 =\frac2d\left[\left(\sum_i c_i^2\right)^2-\sum_i c_i^4\right].
$$

The fractional root mean square fluctuation of a nonzero power is at most $\sqrt{2/d}$. It is zero for one launch and approaches that upper bound when the largest squared contribution divided by the sum tends to zero. Distinct degrees or signs likewise have uncorrelated power estimates conditional on the labels, since the same-launch cross moment between distinct harmonic sectors vanishes. This does not imply independence.

For a matrix bound, write $C=C_\sigma$, $r=\operatorname{rank} C$ and $F=(C^\dagger)^{1/2}$ on its range. With $b_i=F a_i$, the sum $\sum_i b_i b_i^T$ is the identity on that range. Expanding the squared Frobenius norm gives

$$
 \begin{aligned}
 \mathbb E\|F(\widehat C_\sigma-C)F\|_F^2
 &=\frac1d\sum_{i<j}\|b_i b_j^T+b_j b_i^T\|_F^2\\
 &=\frac{r^2+r-2\sum_i\|b_i\|^4}{d}.
 \end{aligned}
$$

The second line uses $\sum_i\|b_i\|^2=r$ and $\sum_{ij}(b_i^T b_j)^2=r$. The sample covariance vanishes on the kernel of $C$. For two clocks each rank is at most two. By Markov's inequality, the spectral norm bound by the Frobenius norm and the union bound, both signs obey

$$
 (1-\epsilon) C_\sigma\preceq\widehat C_\sigma\preceq(1+\epsilon) C_\sigma
 \quad\text{with probability at least}\quad 1-\frac{12}{d\epsilon^2}.
$$

On this event, for $0<\epsilon<1$, any direction with positive denominator and population quotient $t=v^TDv/(v^TSv)$ has empirical quotient bounded by

$$
 \frac{t-\epsilon}{1-\epsilon t}
 \le \widehat t\le
 \frac{t+\epsilon}{1+\epsilon t}.
$$

This follows by inserting opposite extreme multiplicative errors for the two nonnegative sector powers. Both endpoint functions increase in $t$, so the bound also holds between the corresponding maximal quotients, or between the minima. The sample and population sums have the same range on this event.

For illustration, set $\epsilon=\sqrt{240/d}$ and suppose the two-clock, full-column-rank, single-cohort example has $|\xi|=.6$. At $n=500$, $d=249996$ and $\epsilon=0.030985$ rounded upward. The largest empirical generalized eigenvalue lies between **0.57979 and 0.61947** with probability at least 95% under the assumed sampling, using outward rounding. This is a conditional forward probability for **one specified degree**. No angular sampling theorem here accounts for unknown launch counts, detector noise, incomplete access to spatial modes, a choice of degree after examining the data or errors in a cosmological transfer.

## 5. A separate null from spatial support

Suppose one launch can affect points at clock $t$ only within angular distance $L(t)$ of its center. A suitable upper bound is the cap radius plus a bound on the [causal reach](../HDBLAST_COMPACT_PULSE_20261214/cones.md) from launch. At two clocks $t,u$ and two positions separated by $\theta>L(t)+L(u)$, the same launch cannot contribute to both positions. Independent launches give zero cross expectation. Therefore the angular covariance vanishes there. For several types the separation must exceed the largest relevant sum for any contributing launch. This test is informative only if that sum is below $\pi$.

In the [oriented parallel frame](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md#2-angular-projection-and-its-sign) let $P,X$ be the unit plus and cross analyzers. With $\ell=n-1$, set

$$
 E_\ell(\theta)+i O_\ell(\theta)=
 \frac{\sum_{k=0}^{\ell-2}\binom{\ell+2-k}{4} e^{i(\ell-2k)\theta}}
 {\binom{\ell+3}{5}} .
$$

Contracting the addition kernel against the plus analyzer at the first point at clock $u$ gives the following covariances with analyzers at the second point at clock $t$,

$$
 \begin{aligned}
 PP(\theta)&=\sum_{n\ge3}\frac{d}{5V}(C_+(t,u)+C_-(t,u)) E_\ell(\theta),\\
 XP(\theta)&=-\sum_{n\ge3}\frac{d}{5V}(C_+(t,u)-C_-(t,u)) O_\ell(\theta).
 \end{aligned}
$$

Each $C_\sigma$ in a summand belongs to that degree. Finite total mean squared fields suffice for absolute convergence by Cauchy–Schwarz and $|E_\ell+iO_\ell|\le1$. At equal clocks $PP(0)$ is one fifth of the mean squared field. Both functions vanish outside the overlap range under the assumptions above. A nonzero equal-time finite truncation of $PP$ is a trigonometric polynomial with $PP(0)>0$. It cannot vanish on any open interval. Testing the null requires controlling the omitted degrees of the unfiltered covariance.

### Independent checks

[identities.py](identities.py) checks the trace-free second moment with a finite rotational design and the two-clock identities with integer traces and mirror weights 4 to 1. It includes rank loss and mixed cohorts. It enumerates all 1,000 outcomes of three independent draws from the ten signed axes in dimension five to check both sampling variances by integer arithmetic. The signed axes test the assumptions used in the variance proof. They do not simulate the detailed angular distribution of actual harmonics.

A separate support check uses the **applied stress** at one time with $p=12$, a single handedness and channel combination $C+(a/1000)KC$. Its two harmonic factors, after removing overall constants, are $A=1$, $B=n/1000$. The stress is confined to the cap, so the exact covariance at $\theta=.03>2\rho$ is zero. With terms through $n=1024$ the ratios $PP(\theta)/PP(0)$ and $XP(\theta)/PP(0)$ in the truncated sum are about $-0.012850$ and $-0.007731$. Through 8192 both magnitudes are below $10^{-12}$ in the numerical check. The code sums the projector weights by a binomial recurrence. This test demonstrates truncation leakage with a known exact null. It makes no claim of an exact cutoff or a universal accuracy for propagating waves.

The spectrum and these tests concern TT modes on a three-dimensional spatial shell. An observer's two-dimensional sky, an instrument's time series and today's stochastic gravitational-wave energy density each require further physical and observational modeling.

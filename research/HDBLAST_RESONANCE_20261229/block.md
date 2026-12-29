# When do the two scattering paths cancel?

[Finite-time probabilities](block.csv) · [Calculation](block.py) · [Input phases](../HDBLAST_ACTIVATION_20261228/phase.md)

The first populated singlet sectors allowing an odd homogeneous count have $E-C=4$ and even $C\ge4$. Their evolution under the resonant quartic is exactly periodic. The two incoming amplitudes add at first order in time and subtract at half the period. The eight preparations give nearly constructive interference initially and strong suppression at half period. Large changes **within** this family can have very small absolute weight.

## What the probability measures

Take one real field and the normal ordered $\lambda\phi^4/4!$ resonant Hamiltonian. Use dimensionless time $t=\lambda\Delta\eta/(8\Omega)$ with $\Omega=2\pi^2$, so the interaction picture unitary is $e^{-ith}$. The readout is

$$
 P_4(t)=\Pr(E-C=4,\ C\ge4,\ N_1\ \text{odd}).
$$

Here $N_n$ counts **all** particles at frequency $n$, $C=\sum N_n$ and $E=\sum n N_n$. The subscript 4 fixes the excess energy, allowing arbitrarily many particles. The Hamiltonian conserves both $E$ and $C$ and the state has even $C$. Consequently $P_4$ gives a lower bound on the full odd probability. The time samples illustrate the resonant unitary. They imply no particular coupling or available duration. A common free evolution before the experiment only multiplies each fixed energy by a phase, so the [ratios at radius 4](../HDBLAST_ACTIVATION_20261228/phases_320_512_1.csv) also suffice on the free interval after release.

| Source and threshold | Family weight | $P_4(t)/t^2$ at $0^+$ | $P_4(1)$ | Conditional odd at 1 | $P_4(3\pi)$ |
|---|---:|---:|---:|---:|---:|
| A nominal | 0.005782 | 0.01124 | 0.004517 | 78.13% | 2.213e−5 |
| B nominal | 0.005796 | 0.01126 | 0.004528 | 78.12% | 2.217e−5 |
| A lower | 5.460e−8 | 7.135e−7 | 2.365e−8 | 43.31% | 4.807e−11 |
| B lower | 4.664e−8 | 6.113e−7 | 2.017e−8 | 43.25% | 4.054e−11 |
| A middle | 1.157e−7 | 1.187e−6 | 5.417e−8 | 46.82% | 1.261e−10 |
| B middle | 8.807e−8 | 9.014e−7 | 4.127e−8 | 46.87% | 9.590e−11 |
| A upper | 8.754e−7 | 6.660e−6 | 4.514e−7 | 51.57% | 1.279e−9 |
| B upper | 8.807e−7 | 6.723e−6 | 4.537e−7 | 51.51% | 1.286e−9 |

At $t=0.01$ the quadratic approximation differs by less than 0.52% of its prediction in all eight cases. By $t=1$ it overpredicts by factors from 2.49 to about 30.3. For lower B the quadratic extrapolation already exceeds the family's entire weight at that time. At $6\pi$ the odd probability in this family is exactly zero. Other sectors can remain active.

For $\lambda=1$ over the [reference release intervals](clock.csv), the exact probabilities in this family differ by less than 0.007% from their own quadratic predictions. Nominal A gives $7.5704\times10^{-9}$ and lower B gives $9.6618\times10^{-15}$. This family's share of the [full initial quadratic coefficient](rates.csv) is 2.495% for nominal A and only $4.73\times10^{-10}$ for lower B. Agreement in this small family leaves the accuracy of extrapolating the full response open. In the table file, the suffix `unit` uses $\lambda=1$ and the run's own conformal interval.

## Why three amplitudes suffice

A real harmonic at level $n$ transforms as a traceless symmetric tensor of rank $n-1$ in four dimensions. Each factor of the initial squeezed product is an exponential of a scalar pair creator summed over the full level. The state is an $SO(4)$ singlet and the quartic is rotation invariant. Initially $E-C$ is even. At zero excess only the homogeneous mode is occupied. At excess two the only singlet uses two vectors. At excess four the partitions $4$ and $3+1$ have no scalar because their nontrivial representations cannot pair to a singlet. The remaining partitions give one singlet each. Two rank-two tensors admit their scalar contraction, two equal vectors couple once to a traceless rank-two tensor, and four equal vectors yield their norm squared twice. Antisymmetric contractions of equal bosonic vectors vanish. At $C=2$ only the first of these states exists, with $N_1=0$.

Use commuting creation variables $b_i$ for the four vectors, $y_\alpha$ for the nine rank-two tensors and $E^\alpha_{ij}$ an orthonormal basis of real symmetric traceless $4\times4$ matrices. Write $m=N_1$. Each entry below includes the normalized homogeneous number state $|m\rangle$, with its displayed polynomial acting on the vacuum of the remaining levels.

| State | $(m,N_2,N_3)$ | Normalized polynomial |
|---|---|---|
| $U$ | $(C-2,0,2)$ | $y\cdot y/\sqrt{18}$ |
| $V$ | $(C-3,2,1)$ | $\sum E^\alpha_{ij} b_i b_j y_\alpha/\sqrt{18}$ |
| $W$ | $(C-4,4,0)$ | $(b\cdot b)^2/\sqrt{192}$ |

Only $V$ has odd homogeneous count. This basis is complete even with all higher levels present.

## Matrix elements

For a uniform unit four-vector $X$ the harmonics multiplied by $\sqrt{\Omega/n}$ are $1$, $\sqrt2 X_i$ and $2 X^\mathsf{T} E^\alpha X$. Each vertex $T$ is the average of the four corresponding functions multiplied together. The two- and four-point coordinate moments are sums of all Kronecker pairings divided by 4 and 24 respectively. In particular $T_{1223}=E^\alpha_{ij}/3$. With the ordered sum and factor $1/2$ in $h$, the part taking $1+3$ into $2+2$ acts as $\sum E^\alpha_{ij} b_i b_j \partial_{y_\alpha} a_1/3$. Its action on $U$ and the adjoint action on $W$ yield the two off-diagonal coefficients below.

Each diagonal contains $\binom m2 + 2m(N_2/2+N_3/3)$ from pairs involving level one. The remaining contributions are $1,7/3,4$ respectively. For $U$, the sum of squares of the nine rescaled harmonics is 3, giving $3^2/9=1$. For vector pairs the operator is $[(b\cdot b)\Delta_b+2N_2(N_2-1)]/12$, giving $1/3$ on $V$ and 4 on $W$. The mixed $2+3$ pairs on $V$ give another 2. Indeed the squared norm after applying the ordered mixed annihilator $\sum_{i,\alpha}\sqrt2 X_i(2X^\mathsf{T}E^\alpha X)\partial_{b_i}\partial_{y_\alpha}$ is 1 by $\sum_\alpha E^\alpha(X^\mathsf{T}E^\alpha X)=XX^\mathsf{T}-I/4$. The two orderings on each side and factor $1/2$ multiply this by 2.

Removing the common phase gives

$$
 L=h-\binom C2 I
 =\begin{pmatrix}
 (4-2C)/3 & g & 0\\
 g &(1-C)/3 & k\\
 0 & k & -2
 \end{pmatrix},
 \qquad g=\frac{2\sqrt{C-2}}3,\quad k=\sqrt{\frac{2(C-3)}3}.
$$

Its characteristic polynomial is $x(x+(C+1)/3)(x+2C/3)$. For these three distinct roots $\nu$, let $Q_\nu=\prod_{\mu\ne\nu}(L-\mu I)/(\nu-\mu)$. The exact evolution up to common phase is $\sum_\nu e^{-it\nu}Q_\nu$. At $6\pi$ every phase including the removed one is 1.

## Two paths and a phase check

Let $q_n=|z_n|^2$ and $p_0=\prod_n(1-q_n)^{n^2/2}$ be the vacuum probability. Write $C=2j+4$, $s_j=\sqrt{(2j)!}\,\bar z_1^j/(2^j j!)$. Expanding the initial pair exponentials gives the unnormalized vector

$$
 (a_j,0,d_j)=\sqrt{p_0}\left(\sqrt{9/2}\,s_{j+1}\bar z_3,\ 0,\ \sqrt3\,s_j\bar z_2^2\right).
$$

The leading $V$ amplitude is $-it(ga_j+kd_j)$. At $3\pi$ only the root $-(C+1)/3$ has negative phase, so the $V$ amplitude is $-2[Q_{-(C+1)/3}(a_j,0,d_j)^\mathsf{T}]_V$, equal to

$$
 \frac{6(5-C)}{C^2-1}(ga_j-kd_j),\qquad
 ga_j\pm kd_j=\sqrt{2p_0(2j+1)}\,s_j\overline{(z_1z_3\pm z_2^2)}.
$$

The relative phase is unchanged by free rotation. Removing only the coherence between $U$ and $W$ suppresses the cross term in either sign. Relative to this mixture the initial quadratic coefficient is multiplied by $|x+y|^2/(|x|^2+|y|^2)$ and the half-period probability by $|x-y|^2/(|x|^2+|y|^2)$, with $x=z_1z_3$, $y=z_2^2$. These two factors sum to 2. They are 1.9683 and 0.0317 for nominal A and 1.9969 and 0.00314 for lower B. The mixture keeps all coherences inside each singlet.

Summing $|s_j|^2$ gives $f^{-1/2}$ with $f=1-q_1$. The family weight is $p_0[(9/2)q_3(f^{-1/2}-1)+3q_2^2 f^{-1/2}]$. Expanding the unitary through second order in amplitude gives the cubic probability term $2(C-5)\operatorname{Im}[(ga_j)^*kd_j]/3$ per block. Summing gives

$$
 P_4(t)=K_2t^2+K_3t^3+O(t^4),\qquad
 K_2=\frac{2p_0|x+y|^2}{f^{3/2}},\quad
 K_3=\frac{4p_0(4q_1-1)\operatorname{Im}(x\bar y)}{3 f^{5/2}}.
$$

The geometric tail permits termwise differentiation. The cubic term tests the convention that **conjugated** ratios multiply the creators. Conjugating the initial vector reverses the time dependence of this real matrix.

## Reproduce and check

Run `python3 -IB block.py` with NumPy and SciPy. Add `--write` to regenerate [the table](block.csv). Rows marked `4` isolate $C=4$ and rows marked `all` sum even $C\ge4$. The `odd` fields are joint probabilities. The suffix `mix` denotes the endpoint mixture, `average` the average over a full period obtained by adding squared spectral amplitudes, and `ratio` columns divide by $K_2t^2$. The rows use $0\le j<512$. The two squared amplitudes in each row of the sum individually decay at least geometrically with ratio $q_1<0.91$. Hence the omitted probability at **any** time divided by the family weight is below $0.91^{512}/0.09<1.2\times10^{-20}$ before roundoff. This bound concerns particle counts for the given 512-level inputs.

For $C=4,6,10$ the program also assembles $h$ from Fock vectors by removing pairs of particles and averaging products of the resulting functions. On $S^3$ write $X=(\sqrt u\cos\alpha,\sqrt u\sin\alpha,\sqrt{1-u}\cos\beta,\sqrt{1-u}\sin\beta)$ with $u$ uniform on $[0,1]$ and independent uniform angles. Nine equispaced points per angle exactly integrate frequencies through eight. The angle average leaves a polynomial in $u$ of degree at most four, integrated by three Gauss nodes. Additional checks compare eigenvalues, matrix exponentials, both Taylor coefficients, half-period amplitudes and recurrence. The singlet calculation leaves higher excess sectors unevaluated and assumes the resonant Hamiltonian throughout.

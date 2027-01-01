# Do the modeled fluctuations obey quantum uncertainty?

Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted analytical and numerical study

[Receiver study](../HDBLAST_COUPLING_20270101/README.md) · [Spectator equations](../HDBLAST_COUPLING_20270101/spectator.md) · [State tests](state.csv) · [Code](channel.py)

**The classical noise prescription fails a necessary quantum test in every one of the 32 sampled finite-momentum cases.** The problem arises during evolution even when the initial covariance is exactly that of the chosen vacuum. The classical sensitivity estimates remain reproducible. Their interpretation as the covariance of a canonical quantum mode fails.

We construct one Gaussian evolution that obeys complete positivity and has the same deterministic response for the first moments of the relevant variables. It changes the fluctuation amplitudes substantially. The construction requires additional noise, an auxiliary state for a finite relaxation time and a momentum variable distinct from a noisy time derivative. There is no microscopic derivation of these resources in HDblast.

## A direct test of the state

Use the [same prepared mode](../HDBLAST_COUPLING_20270101/spectator.md) with $u=H(t-t_i)$ and $x=Xe^{-u}$ for $X=2,5$. Write $q=\Gamma/H$, $g=\gamma/H$, $d=H\tau$ and $\Theta=T/H_{\rm phys}$. Hold the coefficients at their pivot values. In the normalization used for the real mode, take $[y,z]=2i x^3$. This is the canonical free-field assumption. It follows from $z=dy/du$, a canonical momentum proportional to the physical volume times the field derivative, and the initial free mode functions $1-iX,-X^2$ with Wronskian $2iX^3$.

Let $(Y,Z)=(y,z)/x^{3/2}$. Then $[Y,Z]=2i$ and for the symmetrized covariance $V$ the Robertson–Schrödinger uncertainty relation requires

$$
 \det V=\frac{\det\operatorname{Cov}(y,z)}{x^6}\ge 1.
$$

The initial determinant is exactly one. For the original classical white noise in $z$, with zero initial force perturbation at $d>0$, its initial derivative is

$$
 \left.\frac{d}{du}\det V\right|_0
 =4q\Theta\frac{1+X^2}{X^3}-2q-2g\,\mathbf 1_{d=0}.
$$

This follows by differentiating the determinant, since the velocity diffusion is $4q\Theta$ in scaled variables. At positive $d$ the derivative can start positive while the later state fails. The first instant alone is an insufficient test.

Evaluate at $u=.05$, well before horizon crossing. Use every nonzero $X$ row of [the original calibrations](../HDBLAST_COUPLING_20270101/scales.csv), including those that missed the geometric benchmarks.

| $X$ | Range of determinants | At $\tau=.00343$ |
|---:|---:|---:|
| 2 | .42385 to .46508 | .43605 |
| 5 | .20189 to .21617 | .20615 |

The [forward calculation](channel.py) integrates normalized covariances with Radau. An [independent backward integration](check_state.py) uses unscaled variables, terminal response vectors and the integrated noise covariance with DOP853. The two must agree within $2\times10^{-9}$ in the determinant. Normalizing by $x^6$ removes the expected volume dilution. A different commutator, kinetic normalization or choice of momentum needs a new test.

## A failure of the noise law itself

The issue goes beyond that particular input. Write $J$ for the two-dimensional antisymmetric matrix with $J_{12}=1$. A Gaussian map $V\mapsto M V M^T+N$ must satisfy $N+i(J-MJM^T)\succeq0$ for complete positivity in these units. For one mode this requires $\det N\ge(1-\det M)^2$ as well as $N\succeq0$.

With the original prescription and the memory perturbation initialized at zero, $\det M=1-r u+O(u^2)$ with $r=q$ at fixed $d>0$ and $r=q+g$ at $d=0$. A kick enters the velocity immediately and the field after one time integral. Put $D_0=4q\Theta$. The leading noise terms are $N_{ZZ}\sim D_0 u$, $N_{YZ}\sim D_0 u^2/2$, $N_{YY}\sim D_0 u^3/3$. Hence $\det N\sim D_0^2 u^4/12$, while the required lower bound starts at $r^2u^2$. At finite positive temperature and positive $q$ the inequality fails at sufficiently short times. A change to the initial field covariance alone cannot repair this channel.

## A constructive alternative with quantum noise

For positive $d$, add a second canonical pair $(W,P)$ with $W=f/x^{3/2}$ representing the memory force. Start it independently with unit covariance. Use $\Omega=J\oplus J$, $a=3/2-1/d$, $b=g/d$ and scaled quadratures in order $(Y,Z,W,P)$. Evolve the full covariance by $\dot V=A V+V A^T+D$ in time $u$ with

$$
 A=\begin{pmatrix}
 3/2&1&0&0\\
 -x^2&-3/2-q&1&0\\
 0&-b&a&0\\
 1&0&0&a
 \end{pmatrix}.
$$

The auxiliary momentum receives the field but does not feed any of the first three equations. Set $t=e_Y+(2a/b)e_P$ in terms of coordinate vectors. For an arbitrary constant $\lambda>0$ choose

$$
 D=\frac{q}{4\Theta}e_Ye_Y^T+4q\Theta e_Z e_Z^T
   +\lambda tt^T+\frac{b^2}{\lambda}e_W e_W^T .
$$

This is a sufficient construction. To verify it directly, put

$$
 v_1=\sqrt{q/(4\Theta)}e_Y-i\sqrt{4q\Theta}\,e_Z,\qquad
 v_2=\sqrt\lambda\,t-i(b/\sqrt\lambda)e_W .
$$

Then $D-i(A\Omega+\Omega A^T)=v_1 v_1^\dagger+v_2 v_2^\dagger\succeq0$. Integrating this positive matrix by congruence with the drift propagator gives the finite-time channel inequality. Tracing out the independent auxiliary mode preserves complete positivity. For zero relaxation time, drop the auxiliary pair, add $-g$ to the $ZZ$ drift entry and use $v_2=\sqrt\lambda\,e_Y-i(g/\sqrt\lambda)e_Z$.

The new diffusion includes noise in the field quadrature itself. In the stochastic equations $Z$ acts as scaled canonical momentum. One must **not** identify it with the full sample-path derivative of a field undergoing white-noise kicks. The new mean equations still give the original deterministic drift. Complete positivity guarantees admissible Gaussian evolution. It provides no guarantee of a passive material, equilibrium, a positive isolated Hamiltonian, a quiet incoming bath or negligible stress from the new fluctuations.

## How much does this change the earlier test?

Use $A_s(x),B_s(x),C_s(x)$ for the three late projection coefficients called $A,B,C$ in the [series derivation](../HDBLAST_COUPLING_20270101/spectator.md). Define $I_A=\int_0^X x^2 A_s(x)^2dx$ and $I_C$ analogously. At fixed original temperature and expansion rate the new late variance is

$$
 S_\lambda=S_{\rm old}+X^3 d^2 C_s(X)^2+
 \left(\lambda+\frac{q}{4\Theta}\right)I_A+\frac{g^2}{\lambda}I_C .
$$

The second term comes from the initial auxiliary state. For $d=0$ it vanishes and $C_s=B_s$. The least value within this constant-strength family occurs at $\lambda=g\sqrt{I_C/I_A}$ by completing the square. This is a restricted minimum. No universal quantum lower bound on the late variance is claimed.

At $\tau=.00343$ the fixed-input comparisons and the results after repeating the [pivot calibration](../HDBLAST_COUPLING_20270101/scales.md) for $\lambda=1$ are

| $X$ | Original variance | Family minimum | $\lambda=1$ | Refitted variance | Refitted $K$ | Refitted $\chi$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4.403 | 9.013 | 9.029 | 9.043 | .000371 | .848 |
| 5 | 14.207 | 67.239 | 67.395 | 67.926 | .000137 | .718 |

Among the 16 selected response times, seven now pass both geometric tests at $X=2$ and nine at $X=5$. The original counts were four and seven. These counts describe a deliberately selected grid. At $X=5$ the trial preparation occurs above the inverse bulk length. The benchmark with $X=2$ and $\tau=.00343$ still passes, while its inferred dimensionless length changes from 2.97 million to 4.24 million. Holding the homogeneous background fixed isolates the effect of the noise law. A coupled solution would have to include its gravitational backreaction.

The next question is whether the bulk wave and wall degrees of freedom can generate the required fluctuations with an acceptable energy budget. The calculation does not establish the initial quantum state, predict a measured primordial spectrum or give evidence for the proposed higher-dimensional origin.

## Reproduction and references

Keep this directory beside HDBLAST_COUPLING_20270101. With Python 3.12, NumPy 2.3.5 and SciPy 1.17.0, run

    sha256sum -c SHA256SUMS
    python3 -IB check_state.py
    python3 -IB channel.py
    python3 -IB verify_cp.py

[Results](state.csv) give each original determinant, fixed-input projected variances and refitted length, curvature, momentum, temperature and variance. The columns from **ell** onward use the refit. Pass **--write** to channel.py to regenerate. [Forward covariance checks](verify_cp.py) independently verify six fixed-input variances. The tables report numerical calculations with convergence checks.

For Gaussian channels and conventions see [Weedbrook et al.](https://arxiv.org/abs/1110.3234) and [Caruso et al.](https://arxiv.org/abs/0804.0511). For the need to examine position diffusion when completing a friction model see [Bernád, Homa and Csirik](https://arxiv.org/abs/1711.01642). The completion above is a model choice for this test.

[License](LICENSE) · Code MIT · Text and tables CC BY 4.0

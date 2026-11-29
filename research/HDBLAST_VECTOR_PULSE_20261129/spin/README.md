# The spin-one resonance and the probability bound

Two particles can approach with different combinations of spin. Probability conservation applies to each quantum superposition of those combinations. At width 0.035, the earlier equal-helicity, zero-angular-momentum check passed for all pairs in one simulated late-time snapshot. The following extension finds a failure in the angular-momentum-one channel for opposite charges. A numerical diagonalization of the real part of the complete elastic spin matrix gives a maximum of **0.51390525**, above the allowed **0.5**, just below the resonance. This identifies a narrow energy interval where adding the undressed exchange to the prescribed resonance requires a correction. [Earlier test](https://github.com/maldonado-research/HDblast/tree/48fdbd74b9f0a789ed7322522777b6c16251d905/research/HDBLAST_VECTOR_WIDTH_20261121) · [Results](WAVES.json)

| Pair energy divided by mediator mass | Opposite-charge angular-momentum-one result |
|---|---|
| 0.978516927 | Largest eigenvalue reaches 0.5 on the lower side |
| 0.982959460 | Largest eigenvalue reaches its local maximum of 0.51390525 |
| 0.986503477 | Largest eigenvalue returns to 0.5 |

At the maximum, the coherent elastic state that maximizes the real part has diagonal amplitude $0.51390525+0.50039381i$. Its distance from the allowed probability disk is 0.01390540, or **1.94% of its magnitude**. A physical amplitude must change by at least this amount in that state. This gives a lower bound on a correction to the complex amplitude. Its effect on transport requires the corrected scattering law and particle history. The calculation covers a single Dirac flavor and a dedicated massive vector, using the short-range interaction in the published benchmark.

## Definition and normalization

Use units $M=1$, fermion mass $m=1/8300$, $w=0.035$, $g^2=12\pi w$, center-of-mass energy $x=\sqrt{s}$ and $\beta=\sqrt{1-4m^2/s}$. For a particle and antiparticle, use the signed Dirac-current amplitude $g^2(N_s/D_s-N_t/D_t)$, where $D_s=s-1+iw(s+2m^2)\beta$ and $D_t=t-1$. Like-charge scattering has $g^2(N_t/D_t-N_u/D_u)$, where $D_u=u-1$. The current numerators are contracted explicitly with the Minkowski metric. The global sign of the opposite-charge amplitude is chosen so that the isolated elastic pole has positive imaginary part. Squaring the amplitudes and summing over spin reproduces the earlier invariant expressions for both charge combinations. [Scattering kernel](https://github.com/maldonado-research/HDblast/blob/48fdbd74b9f0a789ed7322522777b6c16251d905/research/HDBLAST_CROSSED_VECTOR_20261121/crossed-exploration/check.py)

For both incoming and outgoing states, the spin basis is $(++,+-,-+,--)$. The two signs refer to helicities along the respective particle momenta. Their helicity differences are $(0,1,-1,0)$. Both outgoing spinors rotate about the same $y$ axis, with $z=\cos\theta$. The projected elastic matrix has entries

$$
a^J_{fi}=C\frac{\beta}{32\pi}\int_{-1}^{1} d z\;d^J_{\lambda_i\lambda_f}(\theta)\mathcal M_{fi}(z).
$$

$C=1$ for distinguishable particles and $C=1/2$ in a full ordered basis for identical incoming and outgoing pairs. Permutation leaves null directions in that redundant basis. The code checks the same-sign diagonal against the independent identical-fermion normalization in the parent study. Probability conservation implies $|1+2i v^\dagger a^J v|\le1$ for every normalized $v$. Consequently the eigenvalues of $H^J=(a^J+a^{J\dagger})/2$ must lie between $-1/2$ and $1/2$. Testing spin averages would miss a coherent violating state. The pole is pure $J=1$ with a single nonzero eigenvalue $-y/(s-1+iy)$, $y=w(s+2m^2)\beta$. That eigenvalue reaches the real-part limit on its own, making its low-energy shoulder sensitive to a small positive exchange amplitude. [Helicity partial waves](https://doi.org/10.1016/0003-4916(59)90051-X) · [Finite-mass conventions](https://arxiv.org/abs/1805.07306) · [Identical-pair normalization](https://arxiv.org/abs/2409.16790)

## A bound valid for arbitrarily large angular momentum

The spacelike exchange permits a uniform analytic estimate for *every* integer $J$. For ordered direct $t$ exchange, explicit spinor contraction gives absolute diagonal numerators $2s-6m^2+2m^2z$ for equal helicities and $(s-2m^2)(1+z)$ for opposite helicities. The first exceeds or equals the second by $(s-4m^2)(1-z)$. In each row and column, the two single-helicity flips have magnitude $m\sqrt{s}\sqrt{1-z^2}$, and the double flip has magnitude $2m^2(1-z)$. Thus each absolute row and column sum is at most $2(s+m\sqrt{s}-2m^2)$. These identities hold for both direct charge combinations in the specified phase convention.

Each Wigner rotation matrix entry has magnitude at most one. The angular integral of the numerator bound uses $\int_{-1}^1 dz/|D_t|=2\log(1+s-4m^2)/(s-4m^2)$. Bounding the spectral norm by the geometric mean of the maximum absolute row and column sums gives

$$
\|a^J_t\|_2\le \frac{\beta g^2}{8\pi}\frac{x-m}{x-2m}\log(1+x^2-4m^2).
$$

Reflection $z\mapsto -z$ and exchange of the outgoing spin labels give the same bound for $u$. The factor of $1/2$ for identical pairs and the triangle inequality therefore give this same bound for the antisymmetrized like-charge amplitude. For $2m\le x\le1$, use $\log(1+r)\le r$ to bound the expression by $g^2(1+m-2m^2)/(8\pi)$. For $1\le x\le X$, use $\beta\le1$, $(x-m)/(x-2m)\le(1-m)/(1-2m)$ and $r\le X^2-4m^2$.

Taking $X=71.8311$, the rounded-up energy ceiling for the earlier frozen population, gives a uniform upper bound of **0.448868**. This covers all angular momenta for like charges and all $J\ne1$ for opposite charges. The same conservative envelope stays below 0.5 up to $X=116.8971$. The complete opposite-charge $J=1$ matrix includes the timelike pole and is computed separately. Passing the real-part bound allows finite imaginary or higher-order corrections. Exact unitarity, a unique corrected amplitude, and thermal equilibrium are separate physical requirements.

## Reproduce

The standalone script uses Python, NumPy and SciPy. Its checks compare direct spinor contractions with angular interpolation, both spin sums with invariant formulas, the isolated pole with its rank-one unitary form, the earlier closed-form $J=0$ diagonal with the projection for both charges, and 24 versus 32 Gauss nodes per subinterval. The numerical scan includes $J=0$ through 12. The analytic estimate above covers all higher $J$ in the stated energy range. [Projection code](waves.py) · [Energies, extremal eigenvalues and checks](WAVES.json)

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B waves.py --output WAVES.json
~~~

# Taking the electric response back to time

A zero of a frequency-domain denominator can disappear from a particular response if the numerator vanishes too. A second issue is whether the high-frequency part survives inversion. Here we resolve both for the free magnetic seed and the **original** graph with second correction only above $R=10^6$. The [alternative preparation](modes.md) behaves differently.

Use the constant-mass, homogeneous first variation and notation of [the electric response](electric.md). Let $K_*=\exp(1/a)$, with $a=q^2/(6\pi^2)$ and $q=.303$. For every finite $K\ge R$, except $K_*$ itself, the normalized time response is
$$
 \frac{d_K(\eta)}{d_{0,K}}
 = b_K\cosh(\sigma_K\eta)+
 \int_{[0,\infty)}\cos(\sqrt t\,\eta)\,d\lambda_K(t) .
$$
Here $b_K=0$ below $K_*$, in which case omit the entire first term. Above $K_*$ the growth rate $\sigma_K$ is the positive zero in the Laplace plane and $b_K=2A_K$, twice the positive residue in [electric.md](electric.md). The measure is positive of mass $1-b_K$. Thus the oscillating part has absolute value at most one, however complicated its phases. The representation and the supercritical estimates below hold also at $K=\infty$ by a limit **from above the singular radius**.

## 1. Sign of every spectral weight

First replace $W(r)\,dr$ by a finite positive quadrature on each side of $R$, with distinct interior nodes and exact total weight on each side. Keep $Z_K$ unchanged. The rational denominator is
$$
 D(z)=1-Z_K+c^2/z+\sum_j w_j t_j/(z+t_j),\qquad t_j=\Omega_j^2 .
$$
On any real interval off the poles $D'(z)<0$. The nonreal half-planes contain no zeros by the sign of the imaginary part. There is one zero between successive poles including the pole at zero. The remaining zero is left of all the negative poles for $Z_K<1$ and positive for $Z_K>1$. The count follows from the one-sided limits.

Write $T=A/D=1-H/D$ where $A$ contains the constant and nodes above $R$, and $H$ contains $c^2/z$ and the nodes below $R$. The poles of $D$ are removable in $T$. At a negative zero $-t$ with $t\le\Omega_R^2$,
$$
 A(-t)\ge 1-Z_K+\sum_{\rm high}w_j=C_K>0 .
$$
For $t>\Omega_R^2$, $H(-t)<0$ and $A(-t)=-H(-t)>0$ as well. Thus each negative pole of $T$ has **negative** residue. At a positive zero the numerator is $-H<0$ and the residue is positive. Since $T(0)=0$ and $T(+\infty)=1$ the partial fractions are
$$
 T(z)=b\,\frac{z}{z-\sigma^2}+\sum_j m_j\frac{z}{z+\tau_j},
 \qquad m_j>0,\qquad b+\sum_jm_j=1 ,
$$
with $\tau_j$ the positive squared frequencies of the oscillating terms. At the positive pole $b=-H(\sigma^2)/[\sigma^2D'(\sigma^2)]$. Dividing $T(s^2)$ by $s$ and inverting gives the stated cosine representation for every quadrature.

## 2. Fixed finite radius

Refine the quadratures by shrinking the maximum cell size and assigning the integral of $W$ in each cell to its node. Positive zeros and residues, where present, converge by continuity, monotonicity and local uniform convergence of the symbols and derivatives on positive real compact intervals. For a fixed $K$ the negative frequencies have bounded support uniformly in the refinements. Indeed expansion at large $z$ gives the exact moment identity
$$
 \sum_j m_j\tau_j=
 b\sigma^2+\frac{c^2+\sum_{\rm low} w_j t_j}{1-Z_K}.
$$
More precisely, a bound on the moment gives tightness. A support bound in the subcritical case also follows from
$t\le\Omega_K^2+(c^2+\sum w_j t_j)/(1-Z_K)$
at the outer negative zero, and in the supercritical case from interlacing alone.

Every weakly convergent subsequence has the same transform for $z$ real and above all positive poles. This fixes the measure uniquely by uniqueness of Stieltjes transforms. For example, derivatives at one such $z=z_0$ give all positive moments of $1/(z_0+t)$ after dividing the stable transform by $z$. Together with the mass this fixes a measure on a compact interval by polynomial approximation. The inverse transform therefore equals the unique finite Volterra solution, by uniqueness of the time Laplace transform. The moment identity holds with the sum over low nodes replaced by $\int_0^R W\Omega^2\,dr$.

## 3. Infinite radius and a finite-time consequence

For $K\ge2K_*$ the residue and growth rate converge to their infinite-radius values by the [root estimates](electric.md). The second term in the moment identity is now negative, giving
$$
 \int t\,d\lambda_K(t)\le b_K\sigma_K^2<6\times10^{12}.
$$
The numerical margin is checked in [modes.py](modes.py). This uniform first moment in squared frequency gives tightness and a uniform Lipschitz bound on the oscillatory time signal by Cauchy–Schwarz. The same transform argument fixes a unique limiting stable measure. Weak convergence gives pointwise convergence against each bounded cosine, hence uniform convergence on every compact time interval by equicontinuity. The isolated growing term converges on such intervals too. Finally $d_{0,K}=-cx_0/C_K$ has a finite nonzero limit for a nonzero seed. These facts give convergence of $d$, and of its time integrals determining $y$ and $x$. No uniform estimate on unbounded time intervals is implied.

The result is mathematically convergent **and unstable**. Since $b_K=2A_K$, for $K>K_*$ including the limit,
$$
 \frac{d_K(\eta)}{d_{0,K}}\ge A_K e^{\sigma_K\eta}-1 .
$$
The [rational bounds](electric.py) give a ratio above 1.5 by $\sigma_K\eta=1264$ and above $10^{16}$ by $\sigma_K\eta=1300$. The first threshold is already exceeded for $\eta\ge4.76\times10^{-278}$ in the rescaled units. This calculation uses no floating-point evaluation of an exponential at the shell horizon.

By contrast, below $K_*$ the normalized free amplitude never exceeds one in absolute value. As $K$ approaches $K_*$ from above the positive rate diverges and its residue stays bounded below. Consequently at any fixed positive time the normalized response is unbounded in that one-sided limit. The trajectory limit as $K\to\infty$ is not a smooth continuation of the stable branch through $K_*$. The [finite-band comparisons](spectral.md) concern radii far below this singularity.

The positive pole is a pathology of extrapolating the linear equation with the specified subtraction. At the huge frequencies involved this calculation provides no evidence for a physical runaway, for a cosmological explosion or for a change to gravity.

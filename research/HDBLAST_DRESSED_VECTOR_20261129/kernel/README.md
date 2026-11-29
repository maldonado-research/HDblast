# Angular scattering from the elastic spin-one completions

Changing a spin-one partial wave can alter the direction of collisions well above the energy of its resonance. At a pair energy of 60 vector masses, the two prescriptions increase the opposite-charge quadrupole transport cross section by 13.74% and 14.09%. The corresponding total collision cross sections decrease by 0.34% and 0.33%. Both calculations use the full angular amplitude and finite fermion mass. The quadrupole weight $1-P_2(\cos\theta)$ gives very little weight to almost forward and almost backward scattering. [Energy scan and numerical controls](KERNEL.json) · [Spin-wave definitions and original angular implementation](../../HDBLAST_VECTOR_PULSE_20261129/repair/README.md)

| Pair energy $\sqrt{s}/M_V$ | Quadrupole change, phase product | Quadrupole change, additive $K$ |
|---:|---:|---:|
| 0.982959 | −0.0332% | −1.3940% |
| 2 | −0.0641% | −0.0591% |
| 5 | −0.2139% | −0.1637% |
| 10 | +0.1602% | +0.2825% |
| 30 | +5.3984% | +5.6464% |
| 60 | +13.7393% | +14.0937% |

All percentages compare with the additive pole-plus-exchange amplitude at the same pair energy. These are cross sections in the pair center-of-mass frame. The evolving stress on the shell additionally depends on which particles collide, on their motion relative to the shell, and on later collisions.

## Efficient finite-mass kernel

Work in vector-mass units $M_V=1$, with $m=1/8300$, $x=\sqrt{s}$, $r=s-4m^2$, $\beta=\sqrt r/x$ and $g^2=12\pi(0.035)$. For $u=(1-z)/2$, $z=\cos\theta$, the spacelike denominator has magnitude $1+ru$. The five independent projected direct-exchange numerators are quadratic polynomials in $u$. Explicitly, with $I_n=\int_0^1u^n/(1+ru)\,du$, the entries $(00,01,03,11,12)$ of the $J=1$ matrix $B$ in the ordered spin basis $(++,+-,-+,--)$, divided by $\beta g^2/(16\pi)$, are

$$
\begin{aligned}
 &(2s-4m^2)I_0+(-4s+4m^2)I_1+8m^2I_2,\\
 &-2\sqrt2\,mx(I_1-I_2),\qquad 4m^2(I_1-2I_2),\\
 &2(s-2m^2)(I_0-2I_1+I_2),\qquad -4m^2 I_2 .
\end{aligned}
$$

The generator uses a convergent power series for $r<0.1$ and analytic logarithmic moments for larger $r$. The pole state is $v=(-m/x,1/\sqrt2,-1/\sqrt2,m/x)/\sqrt{1+2m^2/s}$. The symmetric product of elastic phases and the coupled $K$ prescription use this $v$ and exactly the same $B$. Their differences from the isolated pole and undressed $B$ are formed algebraically before rounding, which avoids subtracting nearly equal unit matrices near the pair threshold. The compressed projected amplitudes agree with the independent spinor projection to an absolute matrix-norm difference below $2.1\times10^{-14}$ at the tested energies. [Table generator](../live/dress_table.py)

Only the smooth complex correction $C=48\pi(a_{\rm new}-a_{\rm old})/(g^2\beta x)$ is tabulated. The isolated pole and all spacelike angular denominators are evaluated directly. The archived production table fixes the coefficients used by the sampled trajectories. It can be regenerated independently from the formulas above for a value-by-value comparison. The production grid stores five complex components for each prescription at 2,961 energies from threshold to $x=256$, resolving the resonance on a finer mesh. Linear interpolation in $\log x$ gives a convex combination of neighboring coefficients. The Frobenius norm of $C$ is thus bounded throughout each cell by the larger endpoint norm. The maximum endpoint norms are 3.270899 for the phase product and 1.904527 for additive $K$. The live code reconstructs the differential rate as a positive weighted sum of five squared helicity amplitudes, equivalent to averaging the sixteen spin transitions with their degeneracies. [C++ angular kernel](../live/dressed.hpp)

The two continuum prescriptions are exactly elastic in this partial wave. Interpolation introduces a small numerical residual. The check evaluates exact coefficients at fractions 1/8, 1/2, and 7/8 of every logarithmic mesh interval. At these sampled points, the upper estimates of $\|S_{\rm interp}^\dagger S_{\rm interp}-I\|_2$ are at most $1.01\times10^{-5}$ and $5.61\times10^{-6}$. The estimates are about four times larger on the coarser grid. The bound at each probe follows from $2\|E\|_2+\|E\|_2^2$, where $E=S_{\rm interp}-S_{\rm exact}$, with the Frobenius norm used to bound the spectral norm. The energy interpolation and C++ differential-rate checks have finite sampling coverage.

The direct C++ comparison covers 14 energies and 491 angles per energy, including exact forward and backward scattering. The maximum relative difference from the four-spinor angular calculation is $4.07\times10^{-6}$ for a differential rate and $2.61\times10^{-6}$ for an integrated rate. The two quadrature resolutions used for the reference integrals agree within $3.25\times10^{-12}$ relative. [Validation script](check_dressed.py) · [C++ test driver](read_kernel.cpp)

To reproduce from this directory, supply the adjacent predecessor study and use the system C++17 compiler together with Python, NumPy and SciPy.

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B ../live/dress_table.py --output /tmp/hdblast-dressed-table.txt
OPENBLAS_NUM_THREADS=1 python -I -B check_dressed.py --previous ../../HDBLAST_VECTOR_PULSE_20261129 --table /tmp/hdblast-dressed-table.txt --output /tmp/hdblast-dressed-kernel.json
~~~

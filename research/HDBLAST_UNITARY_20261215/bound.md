# A bound state below the pair threshold

[Study guide](README.md) · [Unitary energy accounting](energy.md) · [Interval calculation](bound.py) · [Finite-time runs](release.csv)

**With constant coupling 0.015, the bare parent survives with probability above 56.9% at every time. Its probability tends to about 76.96%.** At coupling 0.005 the same continuum has a bound state much closer to threshold, with a much smaller parent component. The result is for one initially bare parent and a fixed cutoff of 2.

| Coupling $g$ | Gap below threshold $\epsilon$ | Bound-state probability $Z$ | Limiting bare parent probability $Z^2$ | Limiting cost of sudden switch-off |
|---:|---:|---:|---:|---:|
| 0.005 | $6.52751\times10^{-11}$ | 0.000016407 | $2.69183\times10^{-10}$ | $5.38420\times10^{-14}$ |
| 0.015 | 0.000256346 | 0.877251 | 0.769570 | 0.000548482 |

Energies use the units of the Hamiltonian. The table rounds the enclosures in the script. The last column is the mean work per initial parent required to turn off a previously constant coupling at late times.

## 1. The discrete state

Use $E=1/2$, $Q=E\sqrt{0.9996}$ and $\delta=E-Q$. A pair of energy $Q+z$ has $0\le z\le2$. With $v(z)=\sqrt{\rho(z)}$, set

$$
 \rho(z)=\frac{2Q+z}{2\pi(E+Q)}
 \cos^4\!\left[\frac{\pi}{2}\max(0,z-1)\right],
 \qquad H=\begin{pmatrix} E & g\langle v| \\ g|v\rangle & Q+z\end{pmatrix}
$$

on $\mathbb C\oplus L^2([0,2],dz)$, where the lower diagonal entry is a multiplication operator. This is a bounded self-adjoint Friedrichs model. For an eigenvalue $E_b=Q-\epsilon<Q$, the pair component is $-gv(z)/(\epsilon+z)$ times the parent component. Thus, writing $I_j(e)=\int_0^2\rho(z)/(e+z)^j\,dz$,

$$
 \delta+\epsilon=g^2 I_1(\epsilon),\qquad
 Z=|\langle p|b\rangle|^2=\frac{1}{1+g^2 I_2(\epsilon)} .
$$

Here $|p\rangle$ is the bare parent and $|b\rangle$ the normalized bound state. Since $\rho(0)>0$, the right side of the first equation diverges logarithmically at zero and decreases strictly to zero at infinity. There is exactly one eigenvalue below the band for any nonzero $g$.

This state is sensitive to the assumed threshold weight and the high-energy part of the integral. The proof of existence changes if the weight vanishes at threshold. Altering the cutoff at fixed bare $E$ can shift the pole substantially. No mass renormalization or cutoff-independent prediction is implied.

## 2. Why the limiting probability is the square of the weight

Put $a(t)=\langle p|e^{-iHt}|p\rangle$. The discrete contribution is $Z e^{-iE_b t}$. The remaining spectral measure is positive with mass $1-Z$. Thus $|a(t)|\ge\max(0,2Z-1)$ at every time. For $g=0.015$ the square of this lower bound exceeds 0.56927418.

For the two couplings in the table the rest of the parent measure has an integrable density. To verify this, the parent resolvent for $\operatorname{Im}\zeta>0$ is

$$
 M(\zeta)=\left(\zeta-E-g^2\int_0^2
 \frac{\rho(z)}{\zeta-Q-z}\,dz\right)^{-1}.
$$

* Above the band the denominator increases strictly. At the upper edge it is already positive since $g^2\int\rho(z)/(2-z)\,dz\le g^2\,0.478(1+\pi^4/64)<0.001<2-\delta$. Use $1/(2-z)\le1$ below $z=1$ and $\cos[\pi(z-1)/2]\le\pi(2-z)/2$ above it. This also excludes an atom at the upper endpoint. Outside the band the only pole is the one found in §1.
* At the lower edge and throughout the interior a nonzero parent eigenvector component would require a pair wave proportional to $v(z)/(z-z_0)$ at a point with $v(z_0)>0$. This is not square integrable.
* On each compact interior interval, the imaginary part of the denominator at $\zeta=\lambda+i y$ is bounded below by a positive constant for small $y>0$. Integrate just over $|Q+z-\lambda|\le y$ using the positive local minimum of $\rho$. Hence $-\operatorname{Im}M$ is uniformly bounded there. Stieltjes inversion bounds the measure of every subinterval by a constant times its length, excluding singular spectrum in the interior.

By the Riemann–Lebesgue lemma, $a(t)=Z e^{-iE_b t}+o(1)$. The same reasoning applies to the derivative since the spectrum is bounded. The probability of being in the bound state is $Z$ throughout. Its projection back onto the parent gives the second factor of $Z$ in the limiting bare survival. The remaining bare pair probability includes the pair component of the bound state.

The interaction expectation is
$$
 I(t)=2\operatorname{Re}\big[a(t)^*(i\dot a(t)-E a(t))\big]
 \longrightarrow -2(\delta+\epsilon) Z^2 .
$$
The constant Hamiltonian conserves the total energy $E$. A sudden removal of the coupling changes that energy by $-I(t)$, accounting for the last column. Waiting with the coupling held fixed need not remove the interaction energy.

## 3. Checking the small gap without a spectral grid

Write $\rho(z)=(A+Bz)w(z)$ with $w$ the cosine factor to the fourth power. Since $\int_0^2 w=11/8$, define $P_j=\int w(z)/(z+e)^j\,dz$ and obtain
$$
 I_1=11B/8+(A-Be)P_1,\qquad I_2=BP_1+(A-Be)P_2.
$$
On $[0,1]$ the contributions to $P_1,P_2$ are exactly $\log(1+1/e)$ and $1/[e(1+e)]$. On the tapered panel set $x=z-1$, $c=1+e$. Expand $[3+4\cos(\pi x)+\cos(2\pi x)]/8$ through degree 40. The error in either integral is below $(2\pi)^{41}/41!<1.6\times10^{-17}$ since both denominators exceed one. For moments of $x^n$ against $(x+c)^{-1}$ and $(x+c)^{-2}$ use
$$
 J_0=\log[(1+c)/c],\quad K_0=1/[c(1+c)],\quad
 J_{n+1}=\frac1{n+1}-cJ_n,\quad K_{n+1}=J_n-cK_n .
$$

Run **python3 -I -B bound.py** with mpmath. The script checks the opposite signs at two proposed positive endpoints for each gap, then uses monotonicity of $I_2$ and 80-decimal-digit interval arithmetic to enclose the derived quantities. The calculation concerns the continuum directly. Long-time limits of a finite mode discretization can instead show recurrences. No claim that the finite-time mode grids resolve the smaller gap is needed.

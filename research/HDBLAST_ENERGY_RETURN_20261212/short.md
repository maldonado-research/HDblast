# Short-wave growth with a changing charged background

A short wave could compete with the retained long wave well before the main energy return. Here is a conditional test that follows the moving particles and allows their current to oppose the perturbation. It removes the frozen-distribution assumption of [the local dispersion calculation](filament.md).

**In the linear extrapolation, a trial short wave overtakes the energy of the $n=3$ wave within 420 units of particle time.** We impose the seed at the first post-peak electric zero of each pulse, in the growing set specified below. This assumes the full helical drive extends to a local mode corresponding to $n=10^7$. The same extrapolation exceeds the initial particle energy within 450 units. Changes in pair production or competition for energy could intervene earlier. Once a perturbation becomes important the linear treatment cannot predict its fate.

## Scope and background

Use the two primary zero states with $y_3=0$, retaining the incoming cohorts. Use the same homogeneous shell, time-dependent incident amplitude, reflected flux and rolling scalar equations as [Cloud 8](https://github.com/maldonado-research/HDblast/blob/163cc7ef69eec5270ee45000a1972a6e62e83827/research/HDBLAST_FIRST_SCREENING_20261212/model.md) with the negative-lobe current in this study. A subscript 3 denotes the retained harmonic. For the perturbation, take a flat local patch, a spatially uniform background electric field and no background magnetic deflection. Keep the scalar and geometry homogeneous and prescribed by the background. Neglect collisions, vacuum polarization and perturbations of the birth rule. Newly born cohorts start without perturbations. Include the subsequent magnetic and electric forces on all cohorts.

Set $T=\int_{s_0}^s ds/\alpha$, $a_0$ the contact radius, $\alpha=a/a_0$, and use primes for $T$ derivatives. In these conformal units the comoving wave number is $k=n/(a_0\lambda)$, the helical drive is $g=\alpha Bu/\lambda$ and light speed is one. On $0\le s-s_0\le500$ the following bounds suffice,

$$
s-s_0\le T<501,\quad .999<\alpha\le1,\quad
1.73<g<1.8,\quad .00470<k<.00471,\quad C=2\int dN<3.7\times10^{-6}.
$$

Here $C$ counts both signs in the comoving normalization of the particle calculation. The [arithmetic check](short.py) and the last section verify these bounds for the specified initial states and continuous background equations.

## A bound on the moving current

Take a single spatial Fourier mode along the first axis. Write $A$ for its transverse vector potential in units of comoving momentum per unit charge, and $E_L$ for its longitudinal electric amplitude. Scale the real fields as $\sqrt2$ times the real part of their complex amplitude times the plane wave, so absolute squares give spatial mean squares. The transverse electric field is $-A'$ and the magnetic field is $ik\hat e_1\times A$. Write $A_\pm$ for circular polarization components in an orthonormal basis, with the sign chosen so that $+$ is driven. Maxwell's transverse equations are

$$
A_+''=k(g-k)A_++j_+,\qquad A_-''=-k(g+k)A_-+j_- .
$$

For a particle with sign $\sigma=\pm1$, comoving mechanical momentum $p$ and unperturbed position $X$, let $v=p/\sqrt{|p|^2+\mu^2\alpha^2}$. Then $\|\partial_p v\|\le1/(\mu\alpha)<L_v=3.51$. Label each trajectory by its initial position and momentum or its birth data. Along it the linearized Lorentz force and displacement satisfy

$$
\delta p'=\sigma[-A'+E_L\hat e_1+v\times(ik\hat e_1\times A)]e^{ikX_1},\qquad
\delta X'=\delta v=(\partial_p v)\delta p .
$$

The plane wave phase for the initial position label can be factored out. Only its unit modulus matters. Start the momentum and displacement perturbations at zero. Introduce the nonnegative bounds

$$
P(T)=\int_0^T(|A'|+k|A|+|E_L|)\,dT,\qquad R(T)=\int_0^T P\,dT .
$$

Then $|\delta p|\le P$, $|\delta X|\le L_vR$. Varying the Fourier phase in the charge and current sums gives $-ik\,\delta X_1$ and varying the velocity gives $\delta v$. Consequently Gauss's law $ikE_L=\delta\rho$ and the current sum imply

$$
 |E_L|\le C L_v R,\qquad |j|\le C L_v(P+kR).
$$

These estimates allow arbitrary particle phases, acceleration and changes of direction. No assumed sign of current work is used. The zero initial particle perturbation fixes $E_L(0)=0$. This is a local plane-wave test. The region must support the mode and remain locally homogeneous over the interval.

## A growing set of initial conditions

Let $w=.091$, $\rho=.087$ and

$$
 U=\tfrac12(A_++A_+'/w),\qquad V=\tfrac12(A_+-A_+'/w),\qquad
 Z=(|A_-|^2+|A_-'|^2/w^2)^{1/2}.
$$

Assume $|U(0)|>0$, $|V(0)|\le |U(0)|$ and $Z(0)\le |U(0)|$. This includes a purely magnetic or purely electric seed in the positive helicity and permits a second polarization. It excludes an exact decaying combination. No probability distribution of seeds is assumed.

We show that throughout the interval

$$
 |V|,Z\le |U|,\qquad P\le3|U|,\qquad R\le35|U|,\qquad |U|'\ge\rho|U| .
$$

While the first four inequalities hold, $|A|\le\sqrt5|U|$ and $|A'|\le w\sqrt5|U|$. Hence $|E_L|\le.00046|U|$ and $|j|\le.000042|U|$. Both $k(g\pm k)$ differ from $w^2$ by less than .00024. Adding and subtracting the constant-coefficient equations gives

$$
 |U'-wU|,\ |V'+wV|\le\frac{2(.00024)+.000042}{2w}|U|<.003|U| .
$$

Thus $|U|'>\rho|U|$. For the opposite helicity the rotation with frequency $w$ preserves $Z$, so $Z'\le(.00024+.000042)|U|/w<\rho|U|$. Also $P'\le[2.24(w+.00471)+.00046]|U|<3\rho|U|$ and $R'\le3|U|<35\rho|U|$. At $|V|=|U|$ its upper derivative is negative. All boundary derivatives point inward, which proves the inequalities by a first-exit argument. Norm estimates at zero use upper right derivatives.

The ratio $|V|/|U|$ is at most $\exp[-(w+\rho)T]+.003/(w+\rho)$, hence below .1 at $T\ge30$. Define the transverse wave energy $\mathcal W=(|A'|^2+k^2|A|^2)/2$. Initially $\mathcal W(0)\le(5/2)(w^2+k^2)|U(0)|^2$. Later $|A_+'|\ge.9w|U|$. Therefore

$$
\boxed{\mathcal W(T)>.15\,\mathcal W(0)\exp(.174T),\qquad T\ge30}
$$

within the stated interval. Take a classical trial seed $\mathcal W(0)=5\times10^{-36}$, about $10^{-60}$ in shell density after multiplying by $\epsilon/\alpha^4$. This is an imposed amplitude. At this large harmonic the trial density is below the [earlier one-quantum estimate](https://github.com/maldonado-research/HDblast/blob/163cc7ef69eec5270ee45000a1972a6e62e83827/research/HDBLAST_WAVE_CURRENT_20261212/study/model.md) for a global oscillator. There is no inference here from vacuum fluctuations. By elapsed $s=420$ the linear energy exceeds $.00004$, and by 450 it exceeds $.003$. Compare to the simultaneous long-wave bound $.000011$ and particle bound $.0026$ below. The result concerns local linear growth under the specified extension. A physical short-wave cutoff, different initial state or changed response can alter the conclusion.

## Checking the background throughout the interval

Start with the archived zero files and birth weights. The old count is below $3.64\times10^{-6}$. Its energy is below $.0025$ by $\omega\le |b|+\mu\alpha+\ell$ and $\langle\ell\rangle\le\sqrt{y_b/\pi}$ for birth field $y_b<.032$. Consider the first exit from the following bounds,

$$
.999<\alpha\le1,\quad -.02<H<0,\quad |m_g|<11,\quad
.00018<\phi<.00021,\quad .151<u<.156,\quad
|x_3|<2.1\times10^{-6},\quad |y_3|<.0045,\quad D<.0026 .
$$

Here $m_g$ is the gap mass projected initially at fixed $H$. The initial inequalities and time range imply $4.69<a<4.71$, the ranges of $g,k$ above and $k_3=3/(a_0\lambda)<1.42\times10^{-9}$. The local source is bounded by the dilute rate, since the dephased second-passage factor lies between zero and one. Thus $C'\le q^2 |y_3|^2\exp(-\pi\mu^2\alpha^2/|y_3|)/(2\pi^3)<10^{-30}$. The birth current magnitude is below $10^{-28}$ by dividing that rate by $|y_3|$ and using mean birth energy below one. Both upper functions are increasing in $|y_3|$ with limit zero. The conduction current is bounded by $C$. Consequently

$$
|x_3'|\le k_3|y_3|,\qquad |y_3'|\le1.8|x_3|+C+10^{-28},\qquad
D'\le |y_3|(C+10^{-28})
$$

since the mass work during contraction is nonpositive. Integrating for at most 501 units keeps the wave and particles strictly inside their bounds. Hence $(x_3^2+y_3^2)/2<.000011$.

For the background in shell time $t$, the incident knots give $|j_{\rm inc}|<5$. The boundary coefficient is below 13, $|V_\phi|<16$, the direct scalar debit has magnitude below $10^{-18}$ and total shell density $e<.03$. Substitution in the homogeneous equations gives $|\dot H|<76$, $|\dot u|<180$ and $|\dot m_g|<80000$. Over $\Delta t\le500/\lambda$ these rates, $\dot\phi=u$ and $\dot\alpha=H\alpha$ keep the other bounds strict. This closes the argument without assuming that values sampled on a grid enclose the trajectory.

Run the following beside the supplied inputs. The checker uses rational comparisons treating the archived binary64 numbers as given and lower Taylor sums for positive exponentials. It checks numerical margins in the argument, without validating the spectral extension itself.

    python -I -B short.py

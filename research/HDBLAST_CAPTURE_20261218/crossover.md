# When the long-lived peak reaches the band edge

**HDblast • 18 December 2026 • Internal spectrum**

The inverse-cube lifetime in [the fixed-coupling calculation](threshold.md) depends on how we approach the threshold. We can make that dependence explicit. In the same shared lattice, an even smaller change in coupling can bring a second bound state out of the band. On that boundary the characteristic time grows as the inverse **fourth** power of the mismatch. An ensemble of slightly different systems need not follow either individual curve.

We use one initial antisymmetric excitation, the same infinite lattice and no external drive. All energies and times use the earlier model units. Let $q=g^2/a$ vary. Keep $d=0.125$, $a=0.48$, and let the two bare energies be $d\pm h$ with $h>0$. We use $S_{h,q}$ for the probability on both donors. Define
$$
 b=2W_0-1,\quad B=d(b-1),\quad A=1+dW_0/a,\quad c=3\sqrt6/(2\pi).
$$
The upper of the two lower-edge crossings is
$$
 q_2(h)=\frac{(b+1)d+\sqrt{(b-1)^2d^2+4bh^2}}{2b}
       =d+\frac{h^2}{B}-\frac{bh^4}{B^3}+O(h^6).
$$
Dropping the fourth-order term would move the boundary on the very scale of interest.

## A normalized limit near the crossing

Define the positive quantities
$$
 D=\frac{2dc}{\sqrt a\,B^2},\qquad Q_h=\frac{D^2h^4}{A},\qquad
 E_h=Q_h/A.
$$
For fixed real $\lambda$, take $q=q_2(h)+\lambda Q_h$. The scaled time is $\tau=E_h t$. At $h=0.00125$, $Q_h\simeq1.1223\times10^{-9}$ and $E_h\simeq8.0459\times10^{-10}$. This is a very narrow range in $q$ around a moving target. The original choice $q=d$ lies well outside it.

For $\lambda>0$ set $s=(\sqrt{1+4\lambda}-1)/2$ and $w=2s/(1+2s)$. Otherwise take $s=w=0$. For every fixed $\tau>0$,
$$
 \lim_{h\downarrow0} S_{h,q}(\tau/E_h)=
 \frac1{A^2}\left|
 w e^{i s^2\tau}+
 \int_0^\infty \frac{e^{-ix\tau}\sqrt{x}\,dx}{\pi[(x+\lambda)^2+x]}
 \right|^2.
$$
The term with weight $w$ is the shallow bound state. The integral is the continuum near the edge. Their normalized spectral masses add to one. The original odd spectral measure puts just $1/A$ of its mass on this scale.

At the crossing $\lambda=0$ the continuum has density $1/[\pi\sqrt{x}(1+x)]$. The expression in absolute value is
$$
 e^{i\tau}\operatorname{erfc}(e^{i\pi/4}\sqrt{\tau}).
$$
Indeed set $x=u^2$, insert $1/(1+u^2)=\int_0^\infty e^{-v(1+u^2)}dv$ and use the Gaussian integral first at positive Laplace parameter, then take the boundary value. The large-$\tau$ asymptotic of the **limiting probability** is $1/(\pi A^2\tau)$. For positive $\lambda$ the limiting probability instead approaches $w^2/A^2$. The limits concern $h\to0$ first, then $\tau\to\infty$. A fixed nonzero $h$ can retain a small contribution from the deeper level. Two discrete levels can produce beats.

## Derivation

With the one-site transform of the earlier note, write
$$
 P=d-z-q[(2-z/a)W(z)-1],\qquad
 M=d-q-z[1+(q/a)W(z)],\qquad F=M-h^2/P .
$$
The odd donor resolvent is $1/F$. At $z=0,q=q_2$, $P_0=d-bq_2$ and $M_0=h^2/P_0$. In a small neighborhood of zero use
$$
 W(z)=W_0-c\sqrt{-z/a}+O(|z|).
$$
The square root is positive below the band, and $\sqrt{-x-i0}=-i\sqrt{x}$ for $x>0$. For negative and complex arguments the same local density calculation works by integrating the leading square root against $(E-z)^{-1}$ and subtracting its value at zero. With $E=a r^2$ the nonanalytic term comes from the integral of $1/(r^2-z/a)$, whose extension to the positive half-line gives $\pi/(2\sqrt{-z/a})$. The omitted tail is analytic near zero. This also gives local uniform expansions off the cut.

For $z=E_h x$ and $q-q_2=\lambda Q_h$, we have $P_0\to-B$ and
$$
 P-P_0=2dc\sqrt{-z/a}+O(h^4),\quad
 F=-(q-q_2)-Az+\frac{h^2(P-P_0)}{P_0P}+o(h^4).
$$
Thus
$$
 Q_h^{-1}F(E_h x)\ \longrightarrow\ -\lambda-x+\sqrt{-x}.
$$
The boundary imaginary part of its reciprocal gives the continuous density in the formula, with the extra $1/A$ from $E_h/Q_h$. For $\lambda>0$ a simple zero occurs at $x=-s^2$. Analytic convergence there gives the moving pole and its odd spectral mass $w/A$ by differentiation. For $\lambda<0$ the second pole is absent by the crossing criterion. At $\lambda=0$ the edge null vector has a nonzero even component for each $h>0$ and fails square integrability.

The continuous mass in normalized units is one when $\lambda\le0$ and $1/\sqrt{1+4\lambda}$ when $\lambda>0$. For nonzero $\lambda$, substitute $x=|\lambda|u^2$ and use
$$
 \int_0^\infty \frac{u^2\,du}{u^4+p u^2+1}=\frac{\pi}{2\sqrt{p+2}}\quad(p>-2).
$$
Inversion $u\mapsto1/u$ equates the integrals with numerator one and numerator $u^2$. Adding them and setting $v=u-1/u$ evaluates the sum. At zero the continuous mass follows by direct integration.

To justify passage to long times, remove the point masses first. The deep level has vanishing odd weight by continuity of its isolated projection. For the continuous density subtract its minimum with the $h=0,q=d$ continuous background as in [the earlier proof](threshold.md). This minimum converges to the background in $L^1$. The background is $O(E^{-1/2})$ at zero and therefore vanishes pointwise on rescaling by $E_h$ at each $x>0$. The scaled nonnegative remainder has limiting mass $(1-w)/A$, exactly the integral of its pointwise limit. Hence it converges in $L^1$ by taking its minimum with that limit. The shallow atom is treated through convergence of its position and weight separately. The unscaled background vanishes on Fourier transformation at the indicated times.

The even donor amplitude vanishes as well. A small interval about zero contributes at most the square root of its even spectral mass, arbitrarily small in the limit by weak convergence and the absence of an even limiting atom there. The upper edge and exterior are controlled by the odd spectral mass. On compact intervals inside the band the mixed density vanishes uniformly by the matrix inverse and positive lower bound on both local densities. These steps explain the use of total donor probability in the formula and why the result excludes $\tau=0$.

## Numerical checks

[The checker](crossover.py) tests the finite-$h$ density and shallow pole against the limit. It subtracts the exact zero at $q_2$ algebraically before floating-point evaluation. It uses angular quadrature for the lattice resolvent, numerical differentiation for the residue, and an independent oscillatory integral for the critical Fourier transform. [The table](crossover.csv) reports relative density discrepancies over $x=0.1,0.5,1,2,10$ at $\lambda=-1,0,1$. Its last two columns give binding depth in units of $E_h$ and odd atom mass multiplied by $A$, both zero when no shallow level exists.

| Half-split | Largest sampled density discrepancy | Scaled depth at $\lambda=1$ | Scaled mass at $\lambda=1$ |
|---:|---:|---:|---:|
| 0.0025 | 0.002354 | 0.382631 | 0.553077 |
| 0.00125 | 0.000590 | 0.382132 | 0.552859 |
| 0.00015625 | 0.00000922 | 0.381969 | 0.552788 |
| Limit | 0 | 0.381966 | 0.552786 |

At scaled times 0.1, 1, 10 and 100, the critical law gives donor probabilities of 0.311596, 0.116029, 0.016171 and 0.001636. These numbers check the limiting formula. They come from spectral analysis. A finite lattice would eventually recur.

## What survives a distribution of couplings?

Choose a broader family $q=d+u h^2/B$, with $u$ uniform on $[-R,R]$ for fixed $R>0$. The spread shrinks with $h$ in this thought experiment. Averaging means an incoherent mixture of fixed Hamiltonians. It is distinct from randomly varying the coupling during evolution.

For fixed $u<1$, repeat the earlier resonance calculation with $\alpha=1/(AB)$. The zero of $\operatorname{Re}F(E+i0)$ moves to $\alpha(1-u)h^2+O(h^4)$. In the odd inverse resolvent the two imaginary terms at that energy give the rate coefficient
$$
 \gamma(u)=k\sqrt{1-u}+\ell(1-u)^{3/2},\qquad
 k=\frac{D\sqrt{\alpha}}{A},\quad
 \ell=\frac{dc\,\alpha^{3/2}}{A a^{3/2}}.
$$
The change $q-d=O(h^2)$ in the factors of the imaginary terms affects only higher orders. The same positive-density argument as for the fixed coupling then gives a limiting probability $A^{-2}\exp(-2\gamma(u)T)$ at $t=T/h^3$, $T>0$. In particular $k+\ell\simeq46.9041$ recovers the earlier rate.

For $u>1$, substituting $z=h^2 x$ below the band gives $h^{-2}F\to(1-u)/B-Ax$. Its negative zero is simple. The derivative converges near that zero by analytic convergence. The odd spectral mass of the shallow pole thus tends to $1/A$. After removing that pole and the deeper one the continuous part tends in $L^1$ to its original background, by pointwise convergence and equality of limiting masses. The mixed amplitude again vanishes. The limiting total donor probability is $A^{-2}$, irrespective of the phase of this moving level.

The exceptional point $u=1$ has zero sampling probability. Bounded convergence gives the ensemble limit for every fixed $T>0$,
$$
 \lim_{h\downarrow0}\mathbb E S_{h,q}(T/h^3)
 =\frac1{A^2}\left[
 \frac{(R-1)_+}{2R}+
 \frac1R\int_{\sqrt{(1-R)_+}}^{\sqrt{1+R}}
 v\,e^{-2T(kv+\ell v^3)}\,dv\right].
$$
For $R\ge1$ the approach to the plateau is asymptotic to $1/(4A^2 R k^2 T^2)$. Substitute $y=2kTv$ and dominate the resulting integrand by $ye^{-y}$. Each member on the decaying side has a positive exponential rate in the $T$ limit. Averaging over arbitrarily slow rates changes the law. For $R<1$ the lower endpoint is positive and the approach is at least exponentially fast. Taking infinite-time means first and then $h\downarrow0$ gives the same plateau, since each bound level $\psi_j$ contributes $|\langle\psi_j,D_-\rangle|^2\|P_D\psi_j\|^2$ and the deeper level's odd weight vanishes. For equal initial contact amplitudes in magnitude and uniform relative phase independent of the coupling, the limiting plateau is the mean of the odd plateau and the matched even survival $0.32790291$.

### Check against fixed, nonzero mismatch

Use $h_{\rm ref}=0.00125$ and $R=Bdr/h_{\rm ref}^2$ to match the uniform intervals $d(1\pm r)$ of the [finite-mismatch test](spread.md) at this one reference point. The limiting column holds $R$ fixed as $h$ goes to zero. The last column directly integrates the bound-state projections at $h_{\rm ref}$. Both measure long-time means for the odd initial state.

| Relative half-range in $q$ at reference | $R$ | Limiting mean | Finite mean |
|---:|---:|---:|---:|
| 0.01% | 1.03277 | 0.008154 | 0.007534 |
| 0.1% | 10.32772 | 0.232092 | 0.231979 |
| 1% | 103.27721 | 0.254486 | 0.258294 |

The smallest interval just reaches beyond the threshold. The asymptotic expression there overestimates survival by about 8% relative. Neither the uniform spread nor the assumed phases come from observations. [The ensemble checker](ensemble.py) and [its table](ensemble.csv) also give values at $T=0.001,0.01,0.1,1$. Those columns evaluate the limiting law. Direct propagation at the reference splitting would require a separate calculation.

## What is distinctive here?

Threshold power laws have a substantial history. [Garmon et al.](https://arxiv.org/abs/1204.6141) already describe inverse-time survival when a bound state is absorbed at a continuum edge. [Zhang, Xin and Chen](https://arxiv.org/abs/2512.17207) discuss bound states in a multilevel Friedrichs model with factorizable interactions. [Al-Qaiwani and Petrat](https://arxiv.org/abs/2607.29485) analyze approximate exponential decay for a sequence of discrete spectra. [Azizi](https://arxiv.org/abs/2611.01056) studies recapture after a controlled return from a threshold. That protocol would require a time-dependent drive here.

The contribution to this project is the comparison of two parameter paths for its neighboring cubic contacts and the quantitative test of static spread. No claim of historical priority is made. The calculations have no expansion, collisions, hydrodynamic variables or map to measured cosmological time. A useful follow-up is a finite source pulse with a specified energy budget, followed by evolution with a physical collision model. Compare the collision and expansion times to the two model scales before interpreting a temporary plateau.

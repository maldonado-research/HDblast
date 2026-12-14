# Evolving a localized signal in angle

The two calculations use the same cap and temporal pulse on each of four prescribed histories. One uses a local spatial lattice. The other sums global sine modes of an auxiliary periodic problem. They share the shell histories, the scalar reduction and the angular readout. The comparison tests propagation and reconstruction. Any model error common to both can survive it.

## The local calculation

[direct.cpp](direct.cpp) uses the [null coordinates](../HDBLAST_ANGULAR_RESOLUTION_20261214/waves.md) $0\le x\le z\le T=5/47$ with $x=z$ at the shell. It integrates $r,P=-2r_z$ backwards on each outgoing column by fourth-order Runge–Kutta using half-step geometry samples. The coefficients of the [rescaled scalar wave](source.md) are $J=P/(Br^2)$ and $V=J(15r^2/4-1/4+9M/(4r^2))$. Here $M$ is mass. For the grid below $M$ instead denotes the integer number of shell steps.

Use $h=T/M$ and $d=100h/199$. The [diamond and boundary updates](stability.md) advance columns of the triangle using a three-point angular stencil. Each coefficient depends only on the null labels. We can therefore evolve a unit Kronecker impulse at angular site zero for each of the two temporal drives, retaining the shell response $G^{(m)}_{jk}$. It is even in $k$. The impulse is a computational shortcut for solving a translation-invariant finite difference system.

On the signed angular line, put $w(\chi)=N_\rho\chi(1-\chi^2/\rho^2)_+^{12}$. It is the odd extension of $\sin\chi B_\rho$. Copies from the other pole cannot reach this experiment. For an arbitrary receiver $\alpha$, the lattice solution for derivative order $l$ on the shifted grid through the receiver has value

$$
 \sum_{k\in\mathbb Z}G^{(m)}_{jk} w^{(l)}(\alpha-kd).
$$

The sum solves the discrete equations with the exact differentiated source sampled at the shifted sites. A Kronecker basis requires no quadrature factor. For the receivers here only positive $k$ contribute. [pulse.py](pulse.py) differentiates the profile as a product of polynomials, applies the derivatives of $1/\sin\alpha$ and the two angular operators, then divides by $a^{3/2}$. This avoids subtracting nearly equal field values on neighboring angular sites.

**Exact grid support.** Data at $x=0$ vanish. Both drives vanish at step zero. The earliest possible injection is at $i=j=1,k=0$. Each subsequent increment in $i+j$ moves at most one angular step, including at the shell. Induction gives zero for $|k|>i+j-2$. Only $|k|\le2(j-1)$ can reach shell step $j$. The profile and all required derivatives vanish at its endpoints. Accordingly the computed signal vanishes whenever

$$
 2(j-1)d\le\alpha-\rho .
$$

The angular array has an extra halo. The implementation skips only unreachable entries of the impulse calculation. A full-array run on the flat control gives bitwise identical shell values. The output receives no cutoff in time.

**The gap between two speed bounds.** The numerical speed $200/199$ exceeds the maximum shell-to-shell speed bound from [the optical geometry](cones.md). For $M=2000$ at the near receiver the grid guarantees zero through $j=239$, the last strictly pre-arrival sample. At the far receiver it guarantees zero through $j=1831$. The physical exclusion holds through $j=1839$ because $t_j+.042(.034)^2t_j^3<\alpha-\rho$ at $t_j=jh$. Thus eight far samples are outside the physical cone and inside the numerical one. The largest simulated norm there is below $3.1\times10^{-28}$ of the corresponding direct peak on this grid, across four runs. That tiny value is a discrete artifact. For the coarser grids the observed value can be larger. The [stability estimate](stability.md) concerns absolute error at fixed smooth input. It does not establish the accuracy of tiny relative amplitudes.

## The comparison with periodic waves

For this short interval one can shorten the period of the odd line problem to $2\pi/q$, provided $2\pi/q>2T+\rho+10^{-6}$. The nearest extra cap is then farther from every receiver than the maximum causal reach. By finite propagation the exact line solutions on this experiment coincide. This auxiliary procedure reproduces the scalar solution locally. Globally its copies give different angular data.

In the sine series only frequencies $n$ divisible by $q$ enter. The coefficients of $w$ are

$$
 \frac{2q}{\pi}\int_0^\rho w(s)\sin(ns)\,ds
 =\frac{qn}{2\pi^2}\frac{A_p(n\rho)}{A_p(\rho)} .
$$

Use the [previous implicit characteristic integrator](../HDBLAST_ANGULAR_RESOLUTION_20261214/characteristic.cpp) for $\lambda=n^2-1$ with both temporal drives. Differentiate each sine analytically. The main calculation uses $q=24$ through $n=6144$ inclusive, or 256 frequencies per drive. At $M=1000$ double the cutoff and then also change $q$ to 20. The first comparison changes the normalized traces by up to $1.84\times10^{-7}$, the second by less than $1.4\times10^{-10}$. Finite global sums have no exact causal support. The [immediate leakage argument](source.md) applies here as well because the highest retained shifted degree has nonzero algebraic prefactor. Agreement after cutoff changes by itself cannot establish convergence in time.

## Numerical checks and definitions

* The norm of a trace is the largest sampled Euclidean length of the two polarizations. In [waves.csv](waves.csv), divide the strict pre-arrival norms and the norm of the method difference by the direct peak for that receiver and grid. The peak covers $[0,T]$ only. In particular the run ends shortly after the far pulse starts. The columns for grid support and physical exclusion use inclusive sample indices from zero. The final columns give extrema of the interior coefficients and the minimum margin $2-h^2(V+4J/d^2)/8$.
* In [convergence.csv](convergence.csv) restrict all three grids to the common 501 clocks. For either method with traces $a,b,c$ on successively doubled resolutions, the factor is $\|a-b\|/\|b-c\|$. The change is $\|b-c\|$ divided by the finest direct norm. Compare the two extrapolations $(4c-b)/3$ with that same normalization. The $M=1000$ variations instead use all 1001 clocks and their own direct reference.
* Across both receivers and all four backgrounds the direct factors lie between 4.007 and 4.013. The periodic factors are about 3.99 near and 3.31 far. The largest raw discrepancy at $M=2000$ is 2.023% of a direct peak. The largest gap after extrapolating both methods is 0.110%. Extrapolation is a diagnostic. The far periodic calculation is still approaching second-order behavior.
* [compare.py](compare.py) checks the Bessel weights by 96-point quadrature. An independent flat control uses $J=1,V=0$, a cosine in angle with frequency 0 or 89, $c(t)=1+.3\sin(8t)$ and exact response $u(t)=\int_0^t J_0(k(t-v))(v/T)^3dv$. This follows from the decaying half-line Laplace solution with Neumann transfer $1/\sqrt{s^2+k^2}$. Supply $(t/T)^3-c(t)u(t)$ as the boundary drive. The full time-dependent boundary term then reproduces the prescribed flux. On 80, 160, 320 and 640 steps the larger absolute error falls from $7.34\times10^{-6}$ to $1.15\times10^{-7}$, by a factor near four at each doubling.
* [traces.csv](traces.csv) stores all components on the finest grid for incident history 0 and $R=-.3$. The offline chart shows selected portions. A displayed zero is meaningful only with its support and resolution information.

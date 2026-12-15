# Which charge fluctuation does a common impulse miss?

A charged bath can carry a fluctuation in its composition even when its energy is known. At the charge that minimizes the required external chemical drive in this example, **one quarter of the equilibrium charge variance remains after linear regression on energy**. An impulse that transfers energy and charge in the steady injection ratio makes no direct change to this residual. The distinction matters when choosing the initial fluctuations or specifying how the charged bath relaxes.

Throughout this note $\phi$ and $H$ denote the canonical field $\Phi$ and the physical expansion rate $H_{\rm phys}$ in the [model dictionary](bath.md).

## A thermodynamic benchmark

Use natural units, $C=(N_c/2\pi)^2$, $0<q<1$, $t=q^2$, $T=\kappa_h/(2\pi)$ and charge normalization $r_J>0$. Here $t$ labels the charge. We take the leading Reissner–Nordström expressions in [Sundrum and Xu, equations 1, 19 and 24–26](https://arxiv.org/pdf/2612.08191v1). Their bath chemical potential $\mu=g_5(A_{0,\rm uv}-A_{0h})$ differs from the external drive $B=\dot\phi/F_\phi=g_5 A_{0,\rm uv}$ on the positive branch. The equilibrium reference obeys

$$
 \frac{\mu}{T}=\frac{\sqrt3\pi r_J q}{1-t},\qquad
 \rho=3p=\frac{3\pi^4 C T^4}{2}\frac{1+2t}{(1-t)^4},\qquad
 n=\frac{2\sqrt3\pi^3 C T^3 q}{r_J(1-t)^3}.
$$

Here $\rho$ and $n$ are physical energy and charge densities. These expressions satisfy $(\partial p/\partial\mu)_T=n$. We assume a local grand-canonical cell in the rest frame, large relative to the correlation length, with charge sufficiently long lived to admit an equilibrium susceptibility. This assumption needs a separation of scales. The actual expanding, driven state has no general global equilibrium condition at finite $H/\kappa_h$ (see section I of the paper). The calculation tests a proposed equilibrium limit. It cannot determine the quantum noise of that driven state.

Write $K_{ab}=V\langle\delta a\,\delta b\rangle$ for fluctuations of densities averaged over a cell of proper volume $V$. At fixed $\nu=\mu/T$, the generating function per volume is $\Psi(\beta,\nu)=\ln Z/V=\beta p$, with $\beta=1/T$. Its first derivatives give $-\rho,n$. A second derivative inserts the connected fluctuations of total energy and charge, with a minus sign for each energy derivative. Thus

$$
 K_{\rho\rho}=\Psi_{\beta\beta}=4\rho T,\qquad
 K_{\rho n}=-\Psi_{\beta\nu}=3nT,\qquad
 K_{nn}=\Psi_{\nu\nu}=T\left(\frac{\partial n}{\partial\mu}\right)_T
 =\frac{2\pi^2CT^3}{r_J^2}\frac{1+5t}{(1-t)^2(1+t)} .
$$

The first two coefficients follow from the powers of $T$ at fixed $\nu$. For the last, divide $dn/dq$ by $d\nu/dq$ at fixed $T$.

## The residual direction

Define $I=\delta n-(3n/4\rho)\delta\rho$. This is $n$ times the first variation of $\ln(n/\rho^{3/4})$. The covariance above gives $K_{\rho I}=0$ and

$$
 K_{II}=K_{nn}-\frac{K_{\rho n}^2}{K_{\rho\rho}}
 =\frac{2\pi^2CT^3}{r_J^2(1+t)(1+2t)},\qquad
 \frac{K_{II}}{K_{nn}}=\frac{(1-t)^2}{(1+2t)(1+5t)}.
$$

This Schur complement is positive throughout the stated interval. The residual is uncorrelated with energy. Statistical independence would require more assumptions, for example joint Gaussianity.

For the steady background, the energy and charge balances are $4H\rho=\gamma_b\dot\phi^2$ and $3Hn=\gamma_b F_\phi\dot\phi$. Hence

$$
 \frac{B}{r_J T}=\frac{4\rho}{3nr_J T}
 =\frac{\pi(1+2t)}{\sqrt3\,q(1-t)} .
$$

The logarithmic derivative with respect to $q$ is $(2t^2+5t-1)/[(1+2t)(1-t)]$. Its sign changes once, at $t_*=(\sqrt{33}-5)/4$. The drive ratio diverges at both endpoints. At this minimum it equals about $7.08863$ and the same quadratic identity gives $4(1-t_*)^2=(1+2t_*)(1+5t_*)$. This proves the one-quarter result for the leading equilibrium benchmark.

## Direct forcing and subsequent dynamics

As a separate modeling choice suppose a local scalar source $J$ obeys

$$
 D\rho+\tfrac43\Theta\rho=\dot\phi J,\qquad
 Dn+\Theta n=F_\phi J .
$$

Here $D$ is the fluid proper-time derivative, $\dot\phi=D\phi$, and $\Theta$ is the volume expansion rate with background value $3H$. This extension assumes a shared source and omits spatial diffusion. A short fluctuation $\delta J$ at fixed background gives a direct increment proportional to $(\dot\phi,F_\phi)$ in $(\rho,n)$. The coefficient in $I$ is $F_\phi-3n\dot\phi/(4\rho)$, which vanishes by the steady balances. The same result follows by taking the difference of the fractional rate equations,

$$
 D\ln(n/\rho^{3/4})=\left(\frac{F_\phi}{n}-\frac{3\dot\phi}{4\rho}\right)J .
$$

The cancellation is instantaneous. Linearizing about a constant steady state at fixed $F_\phi$ with $S=I/n$ gives

$$
 D S=3H\left[\frac{\delta\rho}{4\rho}-S-\frac{\delta\dot\phi}{\dot\phi}\right] .
$$

A common source can therefore drive $S$ indirectly through the other variables. Initial composition fluctuations, diffusion, explicit charge relaxation and their correlations can also matter. A full calculation would have to evolve those degrees of freedom and compare their covariance with the reference. The equilibrium result alone gives neither a primordial power spectrum nor evidence for a particular microscopic source.

## A necessary test for thermal evolution

As a hypothetical closure, try to maintain the equilibrium susceptibilities in the steady background at every instant using only the shared source above. For a comoving cell of proper volume $V\propto a^3$ with no diffusion, write $Y=\delta\dot\phi/\dot\phi$. At leading order its volume can be evaluated on the homogeneous background. The equilibrium target requires

$$
 V\,\mathrm{Var}(S)=K_{SS}=\frac{K_{II}}{n^2}
 =\frac{(1-t)^2}{4t(1+t)}\frac{T}{\rho},
 \qquad D\,\mathrm{Var}(S)=-3H\,\mathrm{Var}(S).
$$

The linear equation for $S$ has no direct white-noise increment. At an instant when the bath covariance is thermal, $\mathrm{Cov}(S,\delta\rho)=0$, and the evolution equation gives

$$
 D\,\mathrm{Var}(S)=-6H\left[\mathrm{Var}(S)+\mathrm{Cov}(S,Y)\right].
$$

The two rates agree only if $\mathrm{Cov}(S,Y)=-\mathrm{Var}(S)/2$. An initially factorized joint state of the scalar and thermal bath fails this local test. The test assumes no independent charge transport or direct stochastic term in $S$. Prior correlations may supply the required covariance.

Assume further a canonical scalar in the classical thermal limit with $V\,\mathrm{Var}(\delta\dot\phi)=T$ for the cell average. The Cauchy–Schwarz inequality requires $V\,\mathrm{Var}(Y)\ge K_{SS}/4$. Since $T/\dot\phi^2=\gamma_b T/(4H\rho)$, this gives

$$
 Q=\frac{\gamma_b}{3H}\ \ge\ Q_{\min}=\frac{(1-t)^2}{12t(1+t)} .
$$

At $t_*$ we have $(1-t_*)^2=3t_*(1+t_*)$, so the bound is exactly $1/4$. Saturation requires perfect anticorrelation of $S$ and $Y$. This is only a necessary condition for this restricted closure. It does not constrain an arbitrary driven state, and the local equilibrium and equipartition assumptions themselves require a microscopic justification.

## Numerical checks

[charge.py](charge.py) differentiates $\Psi$ numerically at 80 decimal digits after inverting $\nu(q)$, checks the covariance, its determinant, the residual and the two steady balances using the independent friction law in equation 24. [Seven rows](charge.csv) report the two chemical potentials divided by $r_J T$, squared correlation, residual fraction, $r_J^2 K_{II}/(2\pi^2CT^3)$ and $Q_{\min}$. The code also tests the sign of the required covariance determinant 10% above and below the bound. Each row is computed with two choices of $T,C,r_J$ to check that the scaled quantities agree. The points at high charge test the algebra only. Control of the expansion close to extremality would need separate analysis.

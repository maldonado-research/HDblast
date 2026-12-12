# Coupling spatial waves to the HDblast shell

## What is being modeled

The starting point is Ricardo Maldonado's [HDblast PR #237](https://github.com/maldonado-research/HDblast/pull/237), archived in [Zenodo 25132061](https://doi.org/10.5281/zenodo.25132061). See the original [model](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_GAUGE_HEATING_20261212/model.md) and [vacuum calculation](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_GAUGE_HEATING_20261212/vacuum.md). We keep the two excited emitters, controller energy 0.01, negative launch sign, moving gap, reflected amplitude and timing convention. We change the initially cold receiving shell by adding a prescribed seed of classical gauge waves, then follow their energy exchange with the rolling field. There is no initial receiver heat. The emitting oscillators and initial wave energy remain inputs.

Let $t=\tau/L$, $H=\dot a/a$, $u=\dot\phi$, $\Phi=\sqrt6 M_4\phi$, $d\eta=dt/a$. The shell metric is $(La)^2(-d\eta^2+d\Omega_3^2)$. Densities use $6M_4^2/L^2$ as unit. Use $L=50$ micrometers and $M_4=2.435\times10^{18}$ GeV. We keep the interaction $\alpha\Phi F^a_{\mu\nu}\widetilde F^{a\mu\nu}/(8\pi f)$. The coupling $B=\sqrt6 M_4\alpha/(2\pi f)$ is set via the previous study's $K$ for comparison. In the wave calculation there is no thermal friction.

## Transverse modes and the averaging assumption

Choose commuting color directions in SU(3), temporal gauge, spatially uniform $\Phi$, and coexact vector harmonics on the unit sphere, orthonormal in the **volume average**. For helicity $\lambda=\pm1$ the curl eigenvalues are $\lambda n$, integers $n\ge2$, multiplicity $n^2-1$ per sign by [Bär, Theorem 5.2](https://arxiv.org/abs/1702.02044). Here $n=3$ is the first harmonic above the invariant modes. Each quadrature can occupy a separate commuting color. Commutators vanish. Coexactness gives zero electric divergence, while the axion contribution to Gauss's law vanishes since $\nabla\Phi=0$. A spatially constant coefficient multiplying that electric field also gives a divergence-free current. No longitudinal mode is sourced in this reduction.

Use the isotropic mean stress, which can be realized as an average over sphere rotations of each pattern with the same modal energies. Averaging the two-index stress gives one third of its spatial trace times the metric, and averaging the energy flux vector gives zero. Integrated scalar work and energy are rotation invariant. This imposes a **homogeneous mean-field approximation** for the geometry and scalar. A single spatial pattern generally has local anisotropic stresses and local variations of $E\cdot B$. We have not evolved the metric or scalar perturbations they would source. Choosing two commuting directions also suppresses scattering into other colors. The model has no microscopic relaxation rate or entropy equation.

Write the physical conformal potential amplitude as $\sqrt6 M_4 L\,q$. Up to a positive common normalization, dropping a total derivative gives the lossless modal Lagrangian
$$
\mathcal L_n=\tfrac12 (|q'|^2-n^2|q|^2+\lambda n B\phi'|q|^2).
$$
Primes denote conformal time. Put $X=nq$, $Y=q'$ and $A=au$. Each $X,Y$ is a two-vector of quadratures in the runs. With optional constant electric damping $\nu\ge0$ and a passive comoving reservoir $Z$,
$$
X'=nY,\qquad Y'=(\lambda BA-n)X-\nu Y,\qquad Z'=\nu\sum_n |Y_n|^2 .
$$
Sums include every selected mode and helicity. The sign of $B$ in the code absorbs $\lambda$. With $\nu=0$ and a prescribed scalar this recovers the archived wave equation. With $B=0$ there is no work from the scalar. With both initial quadratures zero the exact classical solution is zero at all times.

The current is inspired by the form of [Gorbar et al., Eqs. 16 and 40](https://arxiv.org/abs/2109.01651), where conversion to conformal time multiplies a physical conductivity by the scale factor. Here $\nu=La\,\sigma_{\rm phys}$ is **assumed constant**. No de Sitter particle-production formula has been imported. A current from the start itself needs charge carriers or another sink. Energy placed in $Z$ has pressure one third of density and no reverse flow. This is an imposed response, with no calculated microscopic scattering, noise or plasma mass.

## Power balance

Define
$$
r=\frac{\sum_n(|X_n|^2+|Y_n|^2)/2+Z}{a^4},\qquad
G=\frac{B}{a^4}\sum_n \lambda_n X_n\cdot Y_n,\qquad
e=V+u^2/2+r,\quad p=-V+u^2/2+r/3 .
$$
The incident power is $F=j^2$ and the returned power is $R=(j-bu)^2$ with signed incident amplitude $j$. During the pulse,
$$
\begin{aligned}
\dot u&=2bj-(b^2+3H)u-V_\phi-G,\\
\dot H&=a^{-2}-2\mu/a^4-(1+e)(3u^2+4r)-F-R,\\
\dot\mu&=-2a^4[(1+e+H)F-(1+e-H)R].
\end{aligned}
$$
During arrival the code obtains the mass from the two-stream transport and checks this independent mass ledger. After arrival set $j=0$ and use the differential equation. Direct differentiation gives three checks,
$$
\dot r+4Hr=uG,\qquad
\dot e+3H(e+p)=F-R,\qquad
\frac{d}{dt}\left[a^3u+\sum_n\frac{\lambda_n B}{2n}|X_n|^2\right]
=a^3(2bj-b^2u-V_\phi).
$$
The current term cancels between wave and reservoir, while the work on the wave is lost once by the scalar. The net bulk contribution is only $F-R$. The topological coupling adds no separate metric stress. The junction is $H^2=e(2+e)+\mu/a^4-a^{-2}$. The starting density is so small that a junction correction at fixed mass is below double precision. The seed is included in the wave energy and subtracted from the work diagnostic.

## Initial data, comparison and stops

The primary $K=1000$, $\alpha=0.05$ gives $B=5.201356182\times10^9$ and $f\simeq9.1253\times10^6$ GeV. Initially $\phi=u=Z=0$. With $r_i=10^{-60}$ equally split over $N$ harmonic shells, set $s=a_i^2\sqrt{r_i/N}$, $X=(s,0)$, $Y=(0,s)$ in each shell. The single-quadrature cases put all energy in one entry, multiplied by $\sqrt2$. This is a classical test spectrum. There is no subtraction of vacuum power from these runs. The finite oscillator argument in [excursion.md](excursion.md) is a separate test.

The two energy targets $8.0000558\times10^{-8}$ and $7.5494145\times10^{-8}$ are $10^{-4}$ of the earlier 16384-step cold kinetic densities at a common **donor label** (1.25 times switch target). These are chosen benchmarks. Meeting them alone cannot establish a hot history. For the undamped runs use $r-r_i(a_i/a)^4$ by the first reversal or cut. For the current study require $Z/a^4$ alone at the cut. The weaker comparison uses the thermal small-bias requirement at the actual field speed,
$$
D_g=16\pi^2/30,\quad C=(6/D_g)^{1/4}\sqrt{M_4 L},\quad
\kappa=10^{-5},\quad fL=\sqrt{\kappa C^3/K},\qquad
r_{\min}=\left[\sqrt{\frac{D_gK}{\kappa C}}\frac{|u|}{0.1}\right]^4 .
$$
This threshold goes to zero at a reversal. The useful comparisons are at nonzero speeds. No temperature is assigned to the wave or reservoir.

[feedback.patch](feedback.patch) applies to the archived autonomous solver in a temporary directory. The Adams predictor and two corrections for the donor and returning rays use the updated scalar and total stress at every step. The last step brackets a stop. We interpolate with cubic Hermite data in receiver time. The solver diagnostics include the bracketing knot. At a closed cut the incident flux vanishes. Correct the transported mass at fixed $H$ using the junction and continue with DOP853. Stop at reversal, crest, turn, contraction lock or the extra 0.05 proper time limit. No late cold fate is inferred. In the stored cases no extra turn or time-limit stop occurred.

## Separate assumed gas branch

Where the cut has enough energy for small bias we also replace **all** of the wave and reservoir with an ideal bath, keeping $(a,H,\phi,u,\mu,e)$ unchanged apart from the numerical junction projection. That stops the wave force and current. We then apply the archived $K=1000$ thermal equations. To reuse the old initialization exactly, the code passes a temporary speed $\sqrt{u^2+2r}$ and fraction $2r/(u^2+2r)$. The first integrated state recovers $u,r$ and no additional kinetic energy is spent. The timing study postpones only this replacement, keeping the current active in the meantime. Late events are timed from each replacement.

The endpoint requires expansion after a turn, radiation share at least 99% and $\ln(a r^{1/4})\ge34.9570089946$ at 5000. The curvature example assumes complete conversion to visible radiation, 106.75 degrees of freedom and conserved later entropy. These are hypothetical conditions. [Fujita, Mukaida and Tsuji, Eqs. 2.12 and 3.15–3.17](https://arxiv.org/abs/2503.01228) distinguish the growth of a gauge mode, nonlinear scattering and the relaxation of a hot plasma. The hot-plasma rate presupposes a plasma. It cannot date the first collision in this calculation. At $a\simeq4.7$ the $n=3$ momentum is only $3/(La)\simeq0.0025$ eV. Constant coupling and an unscreened, effectively massless mode over this range need physical justification. This is not a Standard Model plasma calculation.

## The size of one quantum

Using the prior single real oscillator normalization, the density corresponding to one free quantum averaged over the sphere is $n/[12\pi^2(M_4L)^2a^4]$. At $a=4.7$ it is about $1.36\times10^{-64}$ for $n=3$ and $2.36\times10^{-56}$ for the analytic short-wave example $n=520135618$. Thus the $10^{-70}$ sensitivity run and the short-wave $10^{-60}$ seed are both below one such unit. They are classical initial values. No discrete particle population or generic quantum preparation follows from prescribing them.

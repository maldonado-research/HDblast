# Can the first gauge waves stay small?

**The cold pulse and a freely growing gauge wave cannot both persist through the tested interval** under the assumptions below. The cold trajectory gives a useful test of when feedback or other physics matters. The test supplies no amount of produced heat.

## From the scalar to one wave

Use the physical scalar $\Phi=\sqrt{6}M_4\phi$, dimensionless receiver time $t$, $u=d\phi/dt$, and conformal time $d\eta=dt/a$. The physical metric is $(La)^2(-d\eta^2+d\Omega_3^2)$. Assume a canonical gauge kinetic term and the interaction $\alpha\Phi F^a_{\mu\nu}\widetilde F^{a\mu\nu}/(8\pi f)$. First take a massless, unscreened linear gauge field in the conformal vacuum at first contact. Drop gauge self-interactions and all feedback on the pulse.

In transverse gauge each real, unit-normalized curl eigenmode on the unit three-sphere has curl eigenvalue $\pm n$ for integer $n\ge2$ ([Bär, Theorem 5.2](https://arxiv.org/abs/1702.02044)). The conformal factors cancel in both action terms. Integrating the interaction by parts gives a contribution $\pm n\alpha\Phi' A^2/(4\pi f)$ to the mode Lagrangian, with primes denoting conformal derivatives. Choose the polarization with reduced restoring force when $u>0$. Then

$$
A''+[n^2-nBau]A=0,\qquad B=\frac{\sqrt{6}M_4\alpha}{2\pi f}.
$$

Compare [Warming up cold inflation, Appendix, Eq. 36](https://arxiv.org/html/2107.07517) and [Fujita, Mukaida and Tsuji, Eq. 3.15](https://arxiv.org/html/2503.01228#S3.E15) for flat-space mode equations. Here the discrete spectrum and time dependence of $au$ matter. A negative squared frequency makes one solution grow. Whether this helps thermalize the shell depends on what stops that growth.

## A bound that allows an unknown phase

Suppose $0<a\le a_{\max}$ and $au\ge m>0$ on a time interval of length $\Delta t$. Set $\beta^2=n(Bm-n)>0$. In variables $(\sqrt n A,A'/\sqrt n)$ the transfer matrix $P$ across this interval obeys

$$
\log\|P\|_2\ge \beta\Delta\eta\ge z=\beta\Delta t/a_{\max}.
$$

Indeed, start the comparison solution at $A=1$, $A'=\beta$. Since $A''\ge\beta^2A$ while $A>0$, the solution stays positive. Applying the positive Green function of $\partial_\eta^2-\beta^2$ with zero initial data to the difference from the exponential shows that both $A$ and $A'/\beta$ grow at least as fast as $\exp(\beta\Delta\eta)$. This proves the norm bound for one test vector.

Let $F_i$ map initial vacuum coordinates to endpoint $i$. The mode equation preserves the Wronskian, so the two singular values are $\exp(\pm s_i)$ with $s_i=\log\|F_i\|_2$. Initial covariance is $I/2$. In units of the free mode frequency its excess electric plus magnetic energy over vacuum is

$$
N_i=\tfrac14\operatorname{tr}(F_iF_i^\top)-\tfrac12=\sinh^2 s_i .
$$

This uses the Maxwell stress. The topological coupling has no separate metric stress. $N_i$ is a single-mode energy diagnostic, with no assumption that particles at intermediate times have a unique definition. Because $P=F_2 F_1^{-1}$, $s_1+s_2\ge z$. Even if the incoming state at the start of the interval is squeezed in just the direction that suppresses subsequent growth, at least one endpoint must satisfy $N_i\ge\sinh^2(z/2)$.

One oscillator carries excess energy $nN_i/(La_i)$ in volume $2\pi^2(La_i)^3$. Dividing its volume average by $\sigma=6M_4^2/L^2$ gives

$$
\max_i r_{{\rm mode},i}\ \ge\ w\sinh^2(z/2),\qquad
w=\frac{n}{12\pi^2(M_4 L)^2a_{\max}^4}.
$$

No sum over modes, colors or polarizations enters. This finite oscillator test is separate from renormalizing the total quantum stress tensor.

## Test on the cold pulse

We selected $0.0008\le t\le0.005$ after inspecting the pulse and checked both source mixtures. For each grid [the script](vacuum.py) includes the knots just outside the two endpoints. The table gives $(\min a)(\min u)$ on these knots and all intervening ones.

| Steps | Mixture 0 | Mixture 1 |
|---:|---:|---:|
| 2,048 | 0.511197 | 0.509245 |
| 4,096 | 0.511196 | 0.509520 |
| 8,192 | 0.511196 | 0.509658 |
| 16,384 | 0.511196 | 0.509727 |

All satisfy $m=0.50$, $a_{\max}=4.71$, $0\le\phi\le0.0012$ and $0<u<0.16$. These bounds hold throughout the piecewise linear interpolants of $a,u,\phi$. They are numerical assumptions about the exact cold solution. The cold material density is below $0.01272+0.16^2/2<0.026$ there.

Take $M_4=2.435\times10^{18}$ GeV, $L=50$ micrometers, $\alpha=0.05$, $\kappa=10^{-5}$, $D=16\pi^2/30$, $C=(6/D)^{1/4}\sqrt{M_4 L}$ and $f=\sqrt{\kappa C^3/K}/L$. This matches the coupling convention for the hypothetical thermal law $\Upsilon=\kappa T^3/f^2$. The vacuum oscillator has no temperature input. Choose $n=\lfloor Bm/2\rfloor$. The interval length making the lower bound equal to one is $\Delta t_1=2a_{\max}\operatorname{asinh}(1/\sqrt w)/\beta$.

| $K$ | $f$ (GeV) | $n$ | $n/(La_{\max})$ (MeV) | $\Delta t_1$ rounded up |
|---:|---:|---:|---:|---:|
| 1,000 | $9.1253\times10^6$ | 1,300,339,045 | 1.090 | $4.657\times10^{-7}$ |
| 10,000 | $2.8857\times10^6$ | 4,112,033,114 | 3.445 | $1.460\times10^{-7}$ |

The test interval lasts 0.0042. Even a small part of it would force the formal energy of a single wave above the entire cold material budget at one endpoint. The durations in the table are analytic consistency limits conditional on the inequalities. They can be shorter than a background sampling step. They give no measured onset time. The conclusion also holds for all $K\ge10^{-4}$ at these fixed constants within the formal unscreened model. At $10^{-4}$ the bound already exceeds one for the full interval. As $B$ increases, $n$ and $\beta^2$ are nondecreasing, including at each upward step of $n$.

## Where this approximation can break

The linear model ignores non-Abelian scattering, screening, confinement and depletion of the scalar. Any of these could invalidate the extrapolation. In particular, a high-temperature coupling gives no assurance of massless, weakly interacting modes at MeV momenta in vacuum. The test assumes constant coupling. It requires an effective theory supporting the relevant modes and scalar motion. A strictly periodic scalar with period $2\pi f$ at these values would traverse many periods on the way to the barrier. Realizing that potential requires extra structure. A controlled seed calculation would follow the gauge fields and scalar together, debit the work from the scalar and test equilibration separately.

Run the first command to check the formulas and the second to repeat the cold histories.

~~~sh
python -I -B vacuum.py
OPENBLAS_NUM_THREADS=1 python -I -B vacuum.py 2048 4096 8192 16384
~~~

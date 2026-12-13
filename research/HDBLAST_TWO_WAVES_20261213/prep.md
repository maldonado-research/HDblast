# How sharply could the seed be prepared?

The [current-free calculation](neutral.md) specifies an exact classical magnetic seed. Consider instead one **real** harmonic 12 oscillator prepared at contact in a coherent state with the same mean field. On a prescribed linear background its growing quadrature at $s=500000$ has a relative standard deviation of **36.93%** for either pulse. Its probability of a reading opposite to the mean is **0.3384%**. These are conditional measurement statistics for one quadrature. They do not assign a physical random current or an initial classical energy to the vacuum.

## Normalization and transfer

Assume the free oscillator at contact has energy per excitation $12/(a_0 L)$ in volume $2\pi^2(a_0 L)^3$. In shell density units this gives $d=12/(12\pi^2 M_4^2L^2a_0^4)$. Use $[\hat x_0,\hat y_0]=i d$ with free density operator $(\hat x_0^2+\hat y_0^2)/2$. A coherent state has equal variances $d/2$ and zero symmetrized covariance. Take means $\sqrt{2r_0}$ and zero with $r_0=10^{-63}$. Its mean occupation above vacuum is $N=r_0/d=1.8334$. The zero-point variance is distinct from this occupation.

Use the supplied incident signal and evolve the scalar and shell with both waves omitted from the background. Propagate the two initial columns $(1,0)$ and $(0,1)$ by $\dot x=ky$, $\dot y=(Bu-k)x$ with $k=12/a$. At the readout, project onto the growing solution for the instantaneous frozen coefficients,

$$
\hat Q=\hat x+\sqrt{k/(Bu-k)}\,\hat y=A\hat x_0+C\hat y_0 .
$$

| Pulse | $A$ | $C$ | Contribution of initial electric variance to total variance | Density of the displaced mean field |
|---|---:|---:|---:|---:|
| 0 | $1.67849\times10^{16}$ | $4.77763\times10^{12}$ | $8.10\times10^{-8}$ | $2.23\times10^{-23}$ |
| 1 | $3.39064\times10^{16}$ | $8.59444\times10^{12}$ | $6.42\times10^{-8}$ | $9.07\times10^{-23}$ |

The last column uses $r_0(x_1^2+y_1^2)/\alpha^4$ from the first transfer column, still tiny compared with $u^2/2\simeq.012$. The fraction in the preceding column is $C^2/(A^2+C^2)$. The initial electric uncertainty contributes very little despite the large final electric field.

## A timing sensitivity

The single observable $R=\hat Q/\langle\hat Q\rangle$ is Gaussian with mean one and standard deviation $\delta=\sqrt{1+(C/A)^2}/(2\sqrt N)$. Its negative tail is $\Phi(-1/\delta)$ with $\Phi$ the standard normal cumulative distribution. A negative reading changes the sign of a linear amplitude. The energy is quadratic.

Use the [frozen timing estimate](neutral.md) to define a proxy $\Delta s=-\tau\ln |R|$, with $\tau=\lambda/\sqrt{(12/4.7)(.155B-12/4.7)}$. A larger amplitude means an earlier turn in that estimate. For $z=\exp(-h/\tau)$,

$$
\Pr(\Delta s\le h)=\Phi((1-z)/\delta)+\Phi((-1-z)/\delta).
$$

For both pulses the central 68% interval is **−3120 to +4565** and the central 95% interval is **−5431 to +12771** in contact time $s$. The mapping uses a classical local growth rate and a single linear readout. It gives no quantum prediction for a nonlinear turn, decoherence, particle production or backreaction. No sampled trajectories or vacuum energy were fed into the shell equations.

Run **python -I -B prep.py** with the nested input archive unpacked. The [script](prep.py) uses DOP853 on every incident segment. Halving the step changes the two coefficients, speed and mean-field density by less than $10^{-9}$ relatively. Switching from 16384 to 8192 launch steps changes them by less than $5\times10^{-6}$ relatively.

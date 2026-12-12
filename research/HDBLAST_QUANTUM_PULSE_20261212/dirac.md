# Direct spinor check of a Sauter pulse

An independent time integration reproduces the exact final occupations for eight test modes to within **$2.90\times10^{-11}$ absolute error**. The pulse is a prescribed homogeneous electric field in flat spacetime. The test checks the single-mode production formula. It omits screening, backreaction, collisions and gravity.

## Equations and boundary conditions

Take $E(t)=E_0\,\mathrm{sech}^2(t/\tau)$ with $E_0=(\sqrt6 M_4/L)\sqrt{2\times10^{-25}}=1.05270347\times10^{-5}$ GeV$^2$, $M_4=2.435\times10^{18}$ GeV and $L=50\times10^{-6}/(1.973269804\times10^{-16})$ GeV$^{-1}$. Set $q=.303$, $m=.000511$ GeV, $\Omega=\sqrt{qE_0}$, $s=\Omega t$, $T=\Omega\tau$, $\mu=m/\Omega$, $k=p_z/\Omega$ and $u=|p_\perp|/\Omega$. Here $k$ is canonical momentum along the field. For each spin, integrate

$$
i\,\partial_s\psi=(z\sigma_z+v\sigma_x)\psi,\qquad
z=k+T\tanh(s/T),\qquad v=\sqrt{\mu^2+u^2}.
$$

For $\theta=\operatorname{atan2}(v,z)/2$ the negative and positive energy eigenvectors are $(-\sin\theta,\cos\theta)$ and $(\cos\theta,\sin\theta)$. Start at $s=-CT$ with the negative eigenvector for $z=k-T$. At $s=CT$ take the squared overlap with the positive eigenvector for $z=k+T$. Constant asymptotic phases have no effect. We integrate the two complex components directly without renormalization. No analytic scattering amplitudes enter this evolution.

The comparison is the mean number per spin and mode, with $w_\pm=\sqrt{v^2+(k\pm T)^2}$,

$$
f=\frac{\sinh[\pi T(2T+w_+-w_-)/2]\sinh[\pi T(2T-w_++w_-)/2]}
{\sinh(\pi T w_+)\sinh(\pi T w_-)} .
$$

The code factors out the leading exponentials before evaluating the hyperbolic functions. This avoids overflow at $T=24$.

## Numerical checks

[The script](dirac.py) runs SciPy DOP853 with relative tolerance $\epsilon$ and absolute tolerance $.003\epsilon$. Each row below is a maximum over the eight modes. The last column checks $|\psi^\dagger\psi-1|$ at $s/T=-3,-1,0,1,3,C$.

| Half-window $C$ | $\epsilon$ | Final absolute error | Squared-norm error |
|---:|---:|---:|---:|
| 4 | $8\times10^{-13}$ | $2.83\times10^{-4}$ | $2.66\times10^{-11}$ |
| 16 | $2\times10^{-9}$ | $1.89\times10^{-7}$ | $7.59\times10^{-7}$ |
| 16 | $8\times10^{-13}$ | $2.90\times10^{-11}$ | $1.17\times10^{-10}$ |

The short run illustrates that a unit spinor can still give a biased answer if the pulse tails are removed too early. For exact time evolution, replacing both omitted tails by their constant asymptotic Hamiltonians changes the state by at most

$$
2\int_{CT}^\infty T[1-\tanh(s/T)]\,ds=2T^2\log(1+e^{-2C}).
$$

This follows by integrating the Hamiltonian difference between unitary propagators. The change in a projector probability is bounded by the pure-state trace distance, which is at most that vector norm difference. The bound is below $1.5\times10^{-11}$ for $C=16$ and $T\le24$. It bounds truncation alone. The largest observed relative occupation error in the tight, long runs was below $1.16\times10^{-10}$. Holding $z=k$ constant with $(T,k,u)=(2,.75,.3)$ gave all positive projections below $10^{-29}$ in the recorded control.

## Why the projection time matters

For $T=1$, $u=.5$, consider two mirrored longitudinal momenta. At each intermediate time use the instantaneous positive eigenvector. At the final time use the asymptotic one.

| $k$ | $s/T=-1$ | Pulse center | $s/T=1$ | Final |
|---:|---:|---:|---:|---:|
| $-.6$ | .000217 | .019157 | .261612 | .274065 |
| $+.6$ | .019408 | .285210 | .280262 | .274065 |

The projections at pulse center differ by a factor above 14, yet the final occupations agree. An intermediate projection depends on the chosen basis and on when the mode crosses the region of small energy gap. It cannot by itself establish a final particle count or an irreversible energy transfer.

Run `python -I -B dirac.py` to repeat the integrations and compare with [the archived modes and control](dirac.json). The checks cover selected momenta and do not validate an integral over the spectrum.

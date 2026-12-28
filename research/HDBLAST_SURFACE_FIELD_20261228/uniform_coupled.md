# Reaction check with rotating oscillator coordinates

[Coupled implementation](uniform_coupled.py) · [Uniform-radius wall method](uniform.md)

The same finite set of oscillators is evolved with the [uniform-radius field and shell](uniform.md) by a different choice of canonical variables. Time $\theta$ here means receiver conformal time, $d\theta=dt/R$, and a prime denotes differentiation in $\theta$. For mode $n$ the prescribed interaction adds $V=R^2 F(\Phi)$ to the squared frequency. Write $Q=\sqrt{2n}q$, $P=\sqrt{2/n}\,p$ and remove the exact free rotation,
$$
 \binom QP=\begin{pmatrix}
 \cos n\theta & \sin n\theta \\
 -\sin n\theta & \cos n\theta
 \end{pmatrix}\binom XY,\qquad
 \binom {X'}{Y'}=\frac{VQ}{n}
 \binom{\sin n\theta}{-\cos n\theta}.
$$
Here $Q'=nP$, $P'=-(n+V/n)Q$. At launch $X=1$, $Y=-i$. For zero potential the variables $X,Y$ are constants. Thus the code integrates no free oscillation phases by time stepping beyond the conformal clock itself.

At each stage compute $w=-\operatorname{Im}(X^*Y)>0$ separately for each mode. With $\omega=\sqrt{n^2+V}$ the instantaneous occupation, vacuum-subtracted conformal energy and variance response are
$$
 N_n=\frac{|\omega Q-i nP|^2}{4n\omega w},\qquad
 E=\sum_n n^2\omega N_n,\qquad
 \Delta=\frac12\sum_n n\left(|Q|^2/w-n/\omega\right).
$$
Only the final occupations are interpreted as out particles when the potential has switched off. The code corrects any drift of $w$ to one after each accepted step by division of $X,Y$ by $\sqrt w$. It checks the uncorrected error first. With an optional output dictionary it returns the largest pre-correction absolute drift and the last occupation array. The accepted-state error alone would be uninformative after projection. The integrator is RK4 with Wronskian normalization, without an exact symplecticity guarantee.

The variance changes the surface momentum equation on each face by a force $-\xi\Delta\nabla_\Phi F/(4R^2)$ per unit area. The total pressure, density and work include the oscillator terms. The radial endpoint iteration updates the scalar trace, oscillators' instantaneous energy, total density, expansion and returned characteristic together. The oscillator amplitudes evolve during the same Runge–Kutta steps. This checks numerical implementation under the specified Hamiltonian, cutoff and subtraction. It does not test the physical choice of those inputs or supply a thermal bath.

## Reproduction

Use Python 3.12 with NumPy and SciPy, keeping the same neighboring source study as for the uniform-radius calculation. The following command runs 160-cell controls. For a 320-cell comparison pass 320 in place of 160 in each call to check. The production values use the higher-order spatial derivative and 128 modes.

    OPENBLAS_NUM_THREADS=1 python3 -IB uniform_coupled.py

    output = {}
    h = run(320, 0, 3.16e-9, Z=.05, mu=8., high=True,
            modes=128, xi=1.e-4, coupling=1., threshold=.0055, output=output)

Use spring 200 and seed $10^{-12}$ for B. Besides the original time-step conditions this code scales the step bound by the largest instantaneous proper frequency. Columns 0–37 retain the [uniform output order](uniform.md) with matter quantities including oscillator contributions. Additional columns are as follows.

| Zero-based columns | Quantities in order |
|---|---|
| 38–43 | Interaction mass squared $F$, conformal energy $E$, variance $\Delta$, oscillator density and pressure, net power from wall per unit area |
| 44–48 | Largest accepted-state Wronskian defect, integrated forward energy, integrated reverse energy, oscillator expansion work, oscillator energy defect |

The last column checks $R^3\rho_q+\int 3p_qR^2dR$ against the integrated net exchange, with contributions from both faces.

# Can the shell switch a local interaction and recover its actuator?

[Study](README.md) · [Calculation](filter.py) · [Recoil](filter_recoil.csv) · [Return bounds](filter_floor.csv) · [Vacuum costs](filter_vacuum.csv)

**The actuator can smooth the switch, but it fails to return to rest.** Consider an oscillator whose equilibrium moves for one natural period. Couple the fourth power of the field to the square of the displacement coordinate. On the recorded inputs the leading recoil survives **every** free delay and tuned period that fit in 0.36 conformal time. For a period of 0.20 and no delay, the offset field gives energy back while the centered field and the control absorb it, to first order in positive coupling. This sign test holds on all four preparation grids.

This is a proposed homogeneous actuator on the shell. Its stiffness, inertia and coupling law are assumptions. The field responds to a local interaction at every point. A single classical coordinate responds to the spatial mean of the quantum force. This approximation leaves out propagation of disturbances along the actuator and quantum fluctuations of the source.

## An autonomous energy budget

Use conformal time, the free cylinder Hamiltonian $H_0$ with vacuum energy removed and $V=\int {:}\phi^4{:}\,d\Omega/(2\pi^2)$ in the [earlier convention](../HDBLAST_UNMEASURED_20261229/uv.md). Retain complete levels through $M$. Start with the same released field, vacuum above three, and disconnected pump. Add an ideal clock $(s,p)$ and oscillator $(q,P)$,

$$
 \mathcal E=|p|+\frac{P^2}{2I}+\frac U2(q-x(s))^2+
         \langle H_0+gq^2 V\rangle ,\qquad
 x(s)=\mathbf 1_{[d,d+T]}(s),\quad U=40,\quad I=U/\Omega^2,\quad \Omega=2\pi/T.
$$

Here $d$ is the free delay after release, $g\ge0$, and $q=P=0$ initially. Different $T$ correspond to different inertias. The initial reserve is $p_0>0$ and $s'=1$ while $p>0$. The field evolves unitarily under $H_0+gq^2 V$. Hamilton's equation includes its reciprocal force,

$$
 I q''+U(q-x)=-2gq\langle V\rangle .
$$

Use finite matrices first, or assume regular evolution for these observables. At the two jumps keep the field, $q$ and $P$ continuous and conserve $\mathcal E$. This is the sharp limit of monotone changes in $x$ on the positive clock branch. The clock pays $U/2$ on entering. At exit it recovers $U/2-Uq_f$. With subscript $f$ evaluated just after the command,

$$
 p_0-p_f=Uq_f=\Delta\langle H_0\rangle
    +\frac U2\left(q_f^2+(q_f'/\Omega)^2\right)+gq_f^2\langle V\rangle_f .
$$

In particular **exact return to rest at the origin requires zero net field work**. Returning only to $q_f=0$ allows the field to lose energy to motion, never to gain it. These statements use the two jumps of this specific actuator. A further stroke or a second source would alter the accounting. If recoil persists, the field can remain coupled after the command.

### Does the clock cross both jumps?

The free variance is $v=M(M+1)/4$. Pointwise normal ordering gives $\phi^4-6v\phi^2+3v^2=(\phi^2-3v)^2-6v^2$, so $V\ge-6v^2$ also under orthogonal compression. For $M=3,4$ and $0\le g\le1/15$, $a=1-12gv^2/U\ge1/2$. The oscillator and field Hamiltonian is bounded below. During the command, subtracting the entry cost from its conserved value gives

$$
 U(a q^2/2-q)\le E,\qquad E=\langle H_0\rangle_{\rm initial}.
$$

Use the [auxiliary radiation clock budget](../HDBLAST_PROBE_20261229/clock.md) $B$, reserving the released pump energy $K$ separately. In all twelve inputs $E\le E+K<19$ and $p_0=B-K-E>580$. At $q=4.5$ the left side is at least 22.5 and increases thereafter. Thus $q_f<4.5$ and $p_f>400$. The constant momentum in the interior exceeds 560. The potential at an intermediate value of $x$ is convex in $x$, so the endpoint costs also cover traversing each jump in the sharp limit. This is a sufficient crossing test. It does not certify the earlier preparation or an available reservoir in the original bulk solution.

The total conformal Hamiltonian has no explicit radius dependence. In the auxiliary continuation the proper wall energy per solid angle scales as $1/R$, retaining the assumed radiation pressure. After a release of length 0.15, this continuation has between 0.35045 and 0.35047 left. The wider test interval $d+T\le0.36$ uses the necessary bound from the expanding branch with nonnegative mass and density above tension.

## Response and recoil

At zero coupling the retarded response to the command is $q_0(t)=1-\cos(\Omega t)$ inside $0\le t\le T$ measured from command start, zero outside. Hence

$$
 \theta=\tfrac32 gT,\qquad g q_0^2=\theta f(t),\qquad
 f(t)=\frac{8}{3T}\sin^4(\pi t/T),\qquad \int_0^T f(t)\,dt=1.
$$

This is the **nominal** area. At finite coupling the actual area follows from the response. For example the crossing test includes nominal area 0.030 at $T=0.30$. Other profiles, including the previously tested polynomial pulse, have different spectra.

Write $V_0(s)$ for the freely evolved mean of $V$ and $Z$ for the linear recoil coefficient. Differentiating the reciprocal equation at fixed $d,T$ gives

$$
 \frac{q'_f}{\Omega}+i q_f=\theta Z+O(\theta^2),\qquad
 Z=-\frac{4\Omega}{3U}R(d,T),\qquad
 R=\int_0^1 e^{-2\pi i u}(1-\cos 2\pi u)V_0(d+Tu)\,du .
$$

The energy left in free actuator motion starts as $U|Z|^2\theta^2/2$. The field work has linear coefficient

$$
 L=U\operatorname{Im}Z=-\int_0^T f(t)V'_0(d+t)\,dt .
$$

The last form follows independently from the interaction-picture commutator, or by integrating by parts. The sign comes from the phase of the prepared field. Dephasing in free energy would give $L=0$. With normal ordering, initially empty higher levels make no contribution to $V_0$. The calculation therefore applies to the stated inputs for any fixed finite $M\ge3$ in the weak limit.

| Finest grid, no delay | $L$ at 0.15 | $L$ at 0.20 | $L$ at 0.30 | Lower bound on $\lvert Z\rvert$ over all allowed delays and periods |
|---|---:|---:|---:|---:|
| Centered | +38.02 | +21.29 | −23.72 | 0.036365 |
| Offset | +30.86 | −12.28 | −128.63 | 0.750953 |
| Ground control | +39.44 | +6.10 | −82.95 | 0.303026 |

The [recoil table](filter_recoil.csv) uses **W1** for $L$, **q1** and **speed1** for the imaginary and real parts of $Z$, and **residual2** for $U|Z|^2/2$. These are derivatives or expansion coefficients. The sign at finite strength requires control of higher orders.

At $T=0.15$, $L$ is positive at $d=0$ and negative at $d=0.15$ on every grid for each preparation. Thus some intermediate delay cancels the linear work in each case. Yet the [joint position and velocity bounds](filter_floor.csv) give $|Z|>0.00342$ throughout $d\ge0$, $T>0$, $d+T\le0.36$ for all twelve recorded inputs. **At a zero of the linear work the velocity coefficient survives.** This excludes a first-order reset in the one-period family. It gives no uniform finite-coupling error estimate as $T$ tends to zero. The small centered margin on the coarsest grid calls for care about preparation errors.

## A different test with vacuum input

Linearly coupling to $q_0$ would reproduce the compact squared-cosine gate with logarithmically divergent weak energy. The quadratic coupling gives a normalized transform at frequency $2m$ of

$$
 F_m=e^{iz}\frac{\sin z}{z}
       \frac{4\pi^4}{(\pi^2-z^2)(4\pi^2-z^2)},\qquad z=mT
$$

with removable limits. This decays as $O(m^{-5})$. In the [four-particle spectrum](../HDBLAST_UNMEASURED_20261229/uv.md) the energy coefficient $W_r=\sum_{m\ge1}2m C_r(m)|F_m|^2$ now converges. Here $W_1$ denotes a **quadratic vacuum coefficient**, distinct from the linear work in the preceding section. $W_4$ counts just four particles in levels four and above. This channel also exists on the excited inputs.

| Period | Vacuum $W_1$ at $M=3$ | At $M=4$ | All levels | All levels, $W_4$ only |
|---|---:|---:|---:|---:|
| 0.15 | 572.29 | 2,454.75 | 28,395,582 | 24,460,697 |
| 0.20 | 555.98 | 2,340.76 | 5,049,455 | 3,885,342 |
| 0.30 | 512.04 | 2,044.95 | 442,209 | 247,271 |
| 0.35 | 485.45 | 1,874.18 | 175,085 | 79,582 |

For vacuum $V_0=0$ so $Z=0$. At fixed cutoff, motion energy is then fourth order or smaller and the endpoint interaction does not contribute through second order. Energy conservation requires $q_f=W_1\theta^2/U+O(\theta^3)$. A vacuum launch that excites particles also leaves recoil. The table takes the weak limit **before** summing modes. The spring stability condition deteriorates with $M$. Convergence of this coefficient supplies no continuum interacting Hamiltonian, finite-area work bound or evidence for plasma formation. A next test is a reset stroke with an explicit second energy transfer.

## Reproduction and checks

Run `python3 -IB filter.py` in this folder. Append `--write` to regenerate the three CSVs. The checks use the standard library and the two linked sibling studies.

1. The [free moments](../HDBLAST_UNMEASURED_20261229/kick_moments.csv) give $V_0=\sum_{h=-6}^6 c_h e^{2ihs}$ with $c_{-h}=c_h^*$. For squared level radii $r_n$ take the mean of $27-18\sum r_n+3\sum n^2 r_n^2/(n^2+2)+6\sum_{i<j}r_i r_j$. These weights follow from the second and fourth angular moments of each radial preparation. The code checks the mean and slope against [kick.csv](../HDBLAST_UNMEASURED_20261229/kick.csv). It also checks the Fourier recoil against a direct Runge–Kutta integration of the linearized oscillator at all 48 reported settings.
2. To certify the delay sweep, harmonic $h$ contributes to $R$ the term $c_h e^{ih(2d+T)}\operatorname{sinc}(hT)[-\pi^2/((hT-\pi)(hT-2\pi))]$. Here $\operatorname{sinc}(z)=\sin z/z$ with value one at zero. Divide the delay and period triangle into $288^2$ triangles of mesh $b=1/800$. For any $u$ in the integral, the range of $d+Tu$ on a cell has length at most $b$. Linear interpolation at the vertices thus incurs error at most $b^2\sup|V_0''|/8$ by Taylor's theorem and the variance bound for a bounded variable. Use $8\sum_{h>0}h^2(|\Re c_h|+|\Im c_h|)$ for the derivative bound and $\int_0^1(1-\cos 2\pi u)du=1$. Project each triangle of vertex values onto a common direction, subtract both error allowances from the minimum projection, then use the cell's largest $T$ in the prefactor of $|Z|$. The $T=0$ edge uses the continuous limit of $R$.
3. The vertex calculation treats the published decimals as exact. Machin's formula with alternating sums encloses $\pi$ within $10^{-36}$. At scale $D=10^{36}$ Taylor polynomials through degree 50 with flooring give initial phase errors below $3/D$. Repeated complex multiplication and flooring give error below $10m/D$ after $m\le20{,}000$ steps. In the sweep $|hT|\le2.16$, both pole distances exceed 0.8, nonzero arguments exceed 0.001 and the coefficient absolute sum over nonnegative harmonics is below 1,000. Substitution bounds phase and kernel errors in $R$ below $10^{-20}$. Final flooring at scale $10^{14}$ leaves total error below the $10^{-12}$ allowance. Sign tests use imaginary components separated from zero by more than this allowance.
4. For the [vacuum sums](filter_vacuum.csv), count ordered harmonic quartets directly at finite cutoff. Independently check the full vacuum probability against $\pi(16\Omega^4-40\Omega^2)/(256\cdot9T)$ from Parseval. Both quadratic denominator factors in the transform stay above 0.01 in absolute value at the evaluated nodes. Using $z\ge0.15$ and the phase precision above, the amplitude error including flooring is below $2\times10^{-19}$. For $z\ge10$, $|F_m|\le800/z^5$. With $C_r\le m^4/8$ and $K=20{,}000$, integral tails are at most $16000/(T^{10}K^5)$ for probability and $40000/(T^{10}K^4)$ for energy. These checks do not enclose errors in the numerical state preparation.

# When does a first measurement change the result?

[Study](README.md) · [Data](paths.csv) · [Clock draw](clock.md) · [Checks](checks.md)

**Measuring first can reverse the direction of the change.** Use the time-dependent local quartic, including creation, annihilation and elastic terms. At duration 0.30, area 0.005 and no free delay, each fine-grid preparation gives a larger pair probability after the switch. If the observer first resolves the total free energy and total particle number and discards the outcome, each gives a smaller probability. Both protocols share the same initial pair population. The sign of the contrast between protocols reverses again at duration 0.15.

## What is being measured?

Use the [released quantum state](../HDBLAST_PROBE_20261229/README.md) after a switch lasting 0.15, with source B, coupling 10, and centered, offset or ground input. The ground control includes the switch even with no incident excitation. Trace out the disconnected pump. The first three scalar harmonic levels have frequencies $1,2,3$ with $1,4,9$ real oscillators on the unit three-sphere. All energies and times are conformal. Write $t_n$ for level occupations, $N=\sum t_n$, $H_0=\sum nt_n$ and $E$ for its eigenvalue.

The detector asks for the normalized radial two-particle state at level two with **all other oscillators empty**, denoted $|e\rangle=|020\rangle$. Its probability $p$ is a lower bound on the probability of that same radial pair in the level-two marginal. This particular state was protected by [resonant dynamics](../HDBLAST_BLOCKS_20261229/higher.md). Free energy and particle number can both change in this experiment. Readout is ideal, with no detector time or work included.

After a free delay $d$, use $H=H_0+\kappa(t)W$ with $W$ the [angular average of the normal-ordered quartic](../HDBLAST_BLOCKS_20261229/local.md). Specify

$$
 \kappa(t)=\frac{\theta}{T}g(t/T),\qquad
 g(s)=140s^3(1-s)^3\quad (0\le s\le1)
$$

and zero outside. Its area is $\theta$. The endpoints have two continuous derivatives. The two durations are 0.15 and 0.30. The tested areas are 0.005, 0.015 and 0.030. For each setting we enclose all $0\le d\le0.36-T$. This interval intentionally includes a little more time than the [auxiliary wall](clock.md) permits. Free evolution after switch-off leaves the detector population unchanged.

| Full grid at area 0.005 | Initial % | Immediate 0.15 % | Measured first 0.15 % | Immediate 0.30 % | Measured first 0.30 % |
|---|---:|---:|---:|---:|---:|
| Centered | 9.226 | 9.147 | 9.175 | 9.331 | 9.181 |
| Offset | 5.062 | 5.001 | 5.037 | 5.078 | 5.040 |
| Ground | 7.366 | 7.244 | 7.327 | 7.405 | 7.331 |

Central estimates at energy cutoff 40, rounded to 0.001 percentage point. See the error columns in [paths.csv](paths.csv). The unmeasured minus measured contrast has the same sign on all four launch grids for each duration. At 0.30 the coarsest offset grid still falls slightly below its starting value. The control shows the effect too. This is a test of retained phases in the model and would be a poor test of the origin of the excitation.

## Building the Hamiltonian

[vertex.py](vertex.py) uses the creation-polynomial representation. Denote creators by $a$, a vector $B$ and a traceless symmetric four by four matrix $C$ in a trace-orthonormal basis. For unit $u$ the creation field is $a/\sqrt2+B^Tu+\sqrt2 u^TCu$. The Hamiltonian is invariant under the full orthogonal group and total particle parity. Following the [invariant basis](../HDBLAST_BLOCKS_20261229/invariant.py), use monomials in $a$, $p_j=\mathrm{tr}(C^j)$ for $j=2,3,4$ and $q_j=B^TC^jB$ for $j=0,1,2,3$. Higher powers reduce by Cayley–Hamilton. This retains the invariant states outside the initially radial product space as well. For any energy cutoff $K$ keep every such even state with $E\le K$.

Angular averaging the fourth power of the creation field gives

$$
 P=\frac{a^4}{4}+a^2(3q_0/4+p_2/2)+a(q_1+p_3/3)
   +q_0^2/8+p_2q_0/8+q_2/2+p_2^2/40+p_4/10 .
$$

For example, even products of $2r$ coordinates of $u$ average to the sum over pairings divided by $4\cdot6\cdots(2r+2)$. Let $L$ be half the Euclidean Laplacian in the 14 creation variables. Then $LP=9a^2+9q_0/2+3p_2$, $L^2P=54$. If $M_f$ multiplies by $f$ and $D=[L,\cdot]$, the normal-ordered operator is

$$
 W=\exp(D)M_{\exp(-L)P}.
$$

Indeed conjugating a creator by $\exp L$ adds its derivative. Applying this to an exponential generating function gives an extra scalar contraction factor, removed by $\exp(-L)$ on the symbol. The parts raising particle number by four, two and zero are $M_P$, $DM_P-M_{LP}$ and $D^2M_P/2-DM_{LP}+27I$. Obtain the two lowering blocks by adjunction. These cannot send a state above the energy cutoff since even three annihilations of frequency one balance one creation of frequency three. Twelve extra energy units suffice for all intermediate and outgoing states.

For a homogeneous creator polynomial $f$ of degree $r$, $D^r M_f/r!$ is its annihilation polynomial. This recursion builds the monomial Gram matrix before Cholesky orthonormalization. Place the separate radial state first in each compatible occupation group with positive phase. The code evaluates $L$ by the product rule with the trace-free symmetric projector for $C$. It checks the radial overlaps against Wick contractions, the symmetry of the number-preserving operator and $\|W e\|^2=288$ from the [independent norm test](speed.md). The [radial check](radial.py) reconstructs both $W$ and the full $W^2$ between **every** pair of radial products through each cutoff by independent coordinate moments. It includes the contribution of all outgoing states, even those omitted in propagation.

## Backward evolution and error control

Evolve only the detector. Write $y(s)=U(T,T-sT)^\dagger e$. By symmetry of $g$ it obeys $y'=i(TH_0+\theta g(s)W)y$, $y(0)=e$. At cutoff $K$, write $V$ for the compressed vertex and $R$ for the block mapping from the retained to the omitted space. On each step of length $h$, use coordinate $0\le z\le1$ and let $g_l$ denote the coefficients of $g(s_0+hz)$. The degree-20 polynomial $Y=\sum_{j=0}^{20}Y_j z^j$ is obtained by matching powers,

$$
 (j+1)Y_{j+1}=ih\left[TH_0Y_j+\theta V\sum_{l=0}^6g_lY_{j-l}\right],\quad j<20 .
$$

Missing indices are zero. Consecutive pieces share endpoints. For a unitary solution, Duhamel's formula bounds the vector error by the integral of the norm of the differential residual. The internal defect is bounded on each step by summing the norms of unmatched right-hand coefficients of orders $k=20,\ldots,26$ divided by $k+1$. The omitted-space part contributes at most

$$
 h|\theta|\sum_j\|RY_j\|\int_0^1 g(s_0+hz)z^j dz .
$$

This uses $g\ge0$. Sum over all steps to obtain $\delta$. The inequality holds in exact arithmetic for any higher occupation cutoff and under unitary evolution on the three levels with the stated common test domain. It needs no cutoff of the *input* state. The [residuals](residual.csv) are floating-point evaluations. The diagnostic excludes roundoff, errors in the vertex and errors inherited from the launch. The largest residual at cutoff 40 is about 0.1122 in vector norm. Stronger pulses therefore have wide intervals even when central estimates are stable. The cutoff here is in free energy, separate from the number of harmonic levels.

## Combining coherences and testing all delays

For each starting radial product $i$, let $v_i$ be its complex vector in the spectator pump. The pure launch is $\sum_i |i\rangle v_i$. The approximate probability is

$$
 p_K(d)=\left\|\sum_i \overline{Y_i(1)}e^{-iE_i d}v_i\right\|^2 .
$$

There is no renormalization of retained amplitudes. The pump's own free unitary cancels. A measurement of $(E,N)$ replaces the single norm square by a sum of norm squares over these blocks. Resolving only $E$ preserves more interference. In [harmonics.csv](harmonics.csv) the convention is $p_K(d)=z_0+2\mathrm{Re}\sum_{h>0} z_h e^{-2ihd}$, with $z_0$ also the energy-dephased probability. The joint result is stored at $h=0$. Free phases differ from the positive exponent convention for [coordinate moments](kick.md).

Sampling 257 equally spaced delays suffices with an interpolation allowance $(\Delta d)^2\sum h^2|z_h|$, from the bound on the second derivative. With $\lambda$ the largest field eigenvalue, the reverse triangle inequality on $\sqrt{\rho}\,y$ gives $|\sqrt p-\sqrt{p_K}|\le\sqrt\lambda\,\delta$. This remains true under projective dephasing because it preserves $\rho\le\lambda I$. Apply it to the interpolated extrema, clipping square roots to their physical range. In the table, lo0 and hi0 cover zero delay, low and high cover the continuous range, and lo_joint and hi_joint cover the initial joint measurement.

At cutoff 40 the smallest lower endpoint is 0.01337559 on the coarse offset grid at $T=0.15$, $\theta=0.030$. Inversion keeps level two even. Thus the [pair and parity test](speed.md) puts the trace distance of the level-two marginal from unrestricted mixtures of equal-temperature free products above $0.01337/(1+1024/19683)>0.0127$ in these 72 numerical comparisons. This statement is conditional on the recorded inputs and numerical precision. The argument does not constrain an ensemble conditioned on exact charges, other pulse shapes, extra angular levels or an open bath.

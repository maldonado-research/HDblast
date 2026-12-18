# One mass inequality for radial pulses and the measured magnetic starts

[Overview](README.md) · [Exact arithmetic](budget.py) · [Starting values](starts.json) · [Derivation of the junctions](timing.md)

## A shorter proof that also permits other wall components

Use $N=\log(a/a_0)$, $C=1+a^{-2}$, and write $\sigma=A(a)+R$. The background $A$ includes tension and is a prescribed function of radius with pressure fixed by separate conservation, $p_A=-A-A_N/3$. Examples are a fixed vacuum plus tension, or these together with independently diluting dust. The counted component $R\ge0$ may contain several species. With no transfer from the prescribed background, suppose
$$
 Y=a^4R,\qquad \dot Y=2a^4J-a^4 H S,\qquad S\ge0.
$$
For a component of pressure $p_R$, $S=3p_R-R$. For radiation plus a stiff field of kinetic density $K$, $S=2K$. A closed gas of massive particles generally has $S<0$ and requires a different choice of components. Use the symmetric mass and Friedmann laws from (1) of the [timing note](timing.md), with $H>0$ and $\mu\ge0$.

For any **constant** $c>0$ let
$$
 D=\mu+2cY,\qquad D_0=\mu_0+2cY_0.
$$
Compare with free dilution $Y=Y_0$ at mass $\mu_0$, defining $\sigma_f=A+Y_0/a^4$ and $H_f^2=\sigma_f^2-C+\mu_0/a^4$. The reference can be algebraic even when the material has $S>0$. Direct substitution gives
$$
\begin{aligned}
 H^2-(\sigma-c)^2&=(D-D_0)/a^4+H_f^2-(\sigma_f-c)^2,\\
 \dot D&=-4a^4[H P_n+(\sigma-c)J]-2ca^4 H S .
\end{aligned}
\tag{1}
$$
Choose $c$ inside **every** interval $[\sigma_f-H_f,\sigma_f+H_f]$ for the radii under consideration. Whenever $D\ge D_0$ one has $H\ge|\sigma-c|$. For $P_n\ge|J|$ this forces $\dot D\le0$ on that set. Thus $D\le D_0$ by the positive-part inequality. Consequently
$$
 R(a_f)\le\frac{Y_0+\mu_0/(2c)}{a_f^4}.
$$
If $A\ge A_{\min}>\sqrt{C_0}$, the choice $c=\min(\sigma_f+H_f)$ always works. Indeed $\sigma_f-H_f\le C/(\sigma_f+H_f)\le\sqrt{C_0}$, and $\sigma_f+H_f\ge A_{\min}$. For $S=0$ this proves the sharp timing result even with prescribed spectator matter. A narrowing pure arrival pulse at a minimizing radius attains the ceiling in the limit by the jump law. The finite-width proof uses bounded background derivatives and takes place on a compact interval of regular expansion. During the shrinking pulse the only potentially unbounded contributions to $\dot H+\dot\sigma$ cancel. This gives another derivation of the [warm case](warm.md) and explains why the vacuum light orbit need not set the optimum in a more general model.

## The inherited Maxwell wave needs a correction

For the registered isotropic mode the normal pressure can be **less** than the magnitude of the current. Let $X,Z$ be the wall electric and radial amplitudes, and $B_m$ the magnetic amplitude. The inherited relations are
$$
 J_M=XZ,\quad P_M=(X^2+Z^2-B_m^2)/2,\quad
 (a^2 B_m)^{\cdot}=2aX.
$$
They imply $P_M\ge|J_M|-B_m^2/2$. Other additive bulk components with $P_i\ge|J_i|$ preserve this lower bound for the total flux and pressure. On $D\ge D_0$, (1) now gives $D_N\le 2a^4 B_m^2$. For $M=a^2|B_m|$, integrate the positive part of $D-D_0$ and use $\mu\ge0$ to obtain
$$
 Y(N)\le Q+\frac1c\int_0^N M(s)^2\,ds,\qquad Q=Y_0+\frac{\mu_0}{2c}.
 \tag{2}
$$
This bounds the contribution of magnetic tension even when the wall emits as well as absorbs.

Assume the sheet stays in $R$ with energy at least $\kappa(X^2+B_m^2)/2$, $\kappa>0$. This explicit extra hypothesis on future sheet coupling matters. Let $H\ge H_{\min}>0$, $\beta=2\sqrt{2/\kappa}/(a_0 H_{\min})$. Faraday's law yields
$$
 M(N)\le M_0+\beta\int_0^N e^{-s}\sqrt{Y(s)}\,ds .
$$
Let $m$ be the largest $M$ up to any finite $N$. Substitute $Y(s)\le Q+m^2s/c$ from (2). Extending this upper integrand to infinity and using concavity of the square root under the unit exponential distribution gives
$$
 m\le M_0+\beta\sqrt{Q+m^2/c}.
$$
For $\beta^2<c$, any $m_*>M_0$ satisfying $m_*\ge M_0+\beta\sqrt{Q+m_*^2/c}$ bounds $m$. The right side has slope less than one. This proves a uniform bound at **every** future stage on the stated branch,
$$
 \boxed{\displaystyle\frac{R(N)}V\le
 \frac{Q+(m_*^2/c)N}{a_0^4 V}e^{-4N}.}
 \tag{3}
$$
In particular the comoving upper bound grows at most linearly in log radius. No bound on the incident fluence alone was assumed.

## Four checkpoint applications

Take $V=0.111$, $A=1+V+D_{\rm dust,0} e^{-3N}$ and $R$ equal to the combined radiation-like density **plus** free scalar kinetic density. Include the Maxwell sheet and any massless products in the first term. Use $\kappa=0.04$. Assume the potential stays fixed, the dust is separate, and no extra work or exotic stress is omitted. These are conditions on continuations. They have not been inferred from data beyond the starting radius.

The [saved simulations](https://github.com/maldonado-research/HDblast/tree/fd352f8cd7a4654dcac07f0f0f927424738a8162/research/HDBLAST_EMITTER_INTERFERENCE_20261203/runs) give four expanding endpoints at $a_0\ge120$. The fixed potential guarantees $H\ge\sqrt{(1+V)^2-C_0}>0.4839$. Hence $c=1.5949$ obeys the common interval condition and $\beta\le0.244$. At the saved inputs
$Q<0.16832$, $M_0<0.08118$. The choice $m_*=0.188$ works and $m_*^2/c<0.0222$. The resulting common envelope decreases from the start.

| Log growth $N$ | Prior radiation-like ceiling | New ceiling including kinetic energy |
|---:|---:|---:|
| 0 | $1.063\times10^{-8}$ | $7.313\times10^{-9}$ |
| 1 | $1.439\times10^{-9}$ | $1.517\times10^{-10}$ |
| 2 | $1.947\times10^{-10}$ | $3.101\times10^{-12}$ |

The fixed coupling condition can itself be checked on the [inherited source-free scalar plateau](https://github.com/maldonado-research/HDblast/blob/fd352f8cd7a4654dcac07f0f0f927424738a8162/research/HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.md). There $a^3\dot\phi$ stays constant, so before any first exit $|\Delta\phi|\le|\dot\phi_0|/(3H_{\min})$. For each start this keeps $\phi$ strictly inside $(0.03000000000006,0.36)$, where $V$ and the coupling stay fixed. This argument needs the original scalar equation with no extra source. A new force could invalidate it.

Both columns are ratios to $V$ rounded up. The [previous bound](https://github.com/maldonado-research/HDblast/blob/fd352f8cd7a4654dcac07f0f0f927424738a8162/research/HDBLAST_BULK_CAUSAL_REACH_20261204/flux/README.md) remains applicable without maintaining this lower bound on sheet coupling. In particular the new estimate cannot be continued through a collapse of the coupling or a release of vacuum energy without redoing the accounting. A tiny upper bound on energy relative to the potential says nothing about whether a trace population equilibrates.

The checker treats the saved decimal inputs as exact, reconstructs $R_0$ from the sheet and half the squared scalar velocity, and uses a rational Taylor lower bound for $e^{4N}$ in the table. This verifies rounding and the stated inequalities conditional on those inputs. It supplies no error enclosure for the original simulations. To verify extraction against the two repository files as well, pass their runs directory to the checker as its only argument.

# Entropy, thermal noise and the need to store work

[Study](../README.md) · [Exact checks](check.py) · [Earlier two-port entropy](../../HDBLAST_JOINT_EMISSION_20261219/modes.md) · [Shell and beam](../../HDBLAST_RETURN_PATHS_20261227/launch.md)

**With at least 98.7% of the power inside twice the nominal angular scale, the local entropy allowance exceeds the emitted energy by over 6.13% in temperature units during the full-power phase.** The estimate allows arbitrary passive transmission spectra and counts correlated local returns jointly. It says how large a reversible work budget is available in the ideal model. Recovering any of it requires a mechanism. Two potential failures are thermal noise from auxiliary ports and loss of the resource through simple rethermalization.

## Which ports are hot?

Use stationary independent bosonic inputs at fixed harmonic copy and angular frequency $\omega$, with a single escaping mode. Include all dissipative channels as ports of a frequency-preserving passive unitary $S$. Keep **all** other outputs accessible locally. Use natural units and write $x=\omega/\Theta$, $m=m(x)=1/(\exp x-1)$ at the true bath temperature $\Theta$. Two cases have the same entropy formula.

* With one thermal input $a$ and all other inputs vacuum, the emitted mean is $tm$ with $t=|S_{ea}|^2$, where $e$ labels the escaping output. The local part of column $a$ has squared norm $1-t$. Rotating the local outputs gives one thermal mode of mean $(1-t)m$ and vacuum in the others. This counts a shared input once through any number of splits, delays and recombinations.
* With one external vacuum input and $r$ independent local thermal inputs, each at $\Theta$, the emitted mean is $tm$ with $t=\sum_{a\ {\rm local}}|S_{ea}|^2=1-|S_{ee}|^2$. The normally ordered local covariance is $m(I-vv^\dagger)$, where $v$ is the local part of the external column and $\|v\|^2=t$. It has one eigenvalue $(1-t)m$ and $r-1$ eigenvalues $m$. This includes noise from **every** locally thermalized loss channel. For a lossless two-port with one hot and one external input the cases coincide.

The reduced states are Gaussian without anomalous moments, so diagonalizing the covariance gives independent thermal modes. With $s(z)=(1+z)\log(1+z)-z\log z$ and $s(0)=0$, the entropy removed locally and its surplus in both cases are
$$
 s_{\rm loc}=s(m)-s((1-t)m),\qquad D_x(t)=s_{\rm loc}-xtm\ge0 .
$$
The difference $s(tm)-s_{\rm loc}$ is mutual information with the emitted mode. Summing the entropies of separate correlated returns overcounts their joint entropy. The surplus is the relative entropy of the depleted local mode against its equilibrium state. Per mode, $\Theta D_x$ bounds work from above for an ideal cyclic converter with a bath at $\Theta$, no access to the emitted mode, and no other resources. Simply thermalizing the depleted mode dissipates this resource. Supplying additional vacuum inputs to a hot device can itself require cooling. A mixture of several hot and several cold inputs generally needs its own covariance calculation.

## A variational bound using only concentration

Let $Z(x)=1/(1-\exp(-x))$. For any $\lambda\ge0$ the Gibbs entropy inequality at trial inverse temperature $(1+\lambda)/\Theta$ gives $s(z)\le(1+\lambda)xz+\log Z((1+\lambda)x)$. At $z=(1-t)m$ this implies
$$
 D_x(t)\ge \lambda xtm-\psi_\lambda(x),\qquad
 \psi_\lambda=\lambda xm-\log Z(x)+\log Z((1+\lambda)x).
$$
Equality occurs for $z=m((1+\lambda)x)$. Convexity and monotonicity of $\log Z$ give $0\le\psi_\lambda\le\lambda xm$. Using $I_j=\int_0^\infty x^j m(x)\,dx=j!\zeta(j+1)$, integration by parts gives
$$
 \int_0^\infty x^3\psi_\lambda(x)\,dx
 =I_4\left[\lambda-\frac{1-(1+\lambda)^{-4}}4\right].
$$

Use [the spherical normalization](../../HDBLAST_THERMAL_BANDS_20261226/modes.md) with $d=1.8\Theta$, $q=\sin^3\theta=(\sqrt{n^2-1}/(dx))^3$, multiplicity $n^2$ and $C_U=800(\Theta/10^6)^5$. At fixed frequency count all copies in $0<q\le Q_c\le1$, blocking the monopole. For a nonnegative mode cost $g(x)$ the all-degree integral is
$$
 {\cal P}_{Q_c}(g)=
 \frac{3 C_U}{d^3 I_4}
 \int_0^\infty g(x)
 \sum_{n\ge2,\ \sqrt{n^2-1}\le x/h} n^2\,dx
 \le \frac{Q_c C_U}{I_4}\int_0^\infty (x+2h)^3g(x)\,dx,\qquad
 h=\frac1{d Q_c^{1/3}} .
$$
Indeed $n\le x/h+1$ and the sum is bounded by the integral of $u^2$ from 0 to $x/h+2$. This also bounds any subset of degrees and frequencies. Taking $g=xm$ yields black power. Taking $g=\psi_\lambda$ bounds the total penalty, with no lower angular cutoff needed. For $Q_c\ge f>0.00004$ and $\Theta\ge680000$, $h<0.000025$ and
$$
 \frac{6hI_3+12h^2I_2+8h^3I_1}{I_4}<\epsilon=0.000051 .
$$

Write $J=wJ_0>0$, $f=1.01J_0/C$, $C=800(\Sigma/0.10278215)^{5/2}$ as in the shell model. Assume $C_U\le C$, as holds for material energy $U\le\Sigma$ at $\Theta=10^6\sqrt{U/0.10278215}$. Suppose fraction at least $b$ of $J$ lies inside $Q_c=Lf$. Integrate the variational inequality there, count all other surplus as zero for a lower bound, and write $j_{\rm loc}$ for the integrated local entropy loss rate. This gives
$$
 \frac{\Theta j_{\rm loc}}{J}-1\ge
 \lambda b-\frac{1.01 L}{w}\left[\lambda(1+\epsilon)-\frac{1-(1+\lambda)^{-4}}4\right].
$$

| Minimum $w$ | $b$ | $L$ | Trial $\lambda$ | Surplus fraction above |
|---:|---:|---:|---:|---:|
| 1 | 0.987 | 2 | 0.144 | 6.13% |
| 1 | 0.90 | 2 | 0.13 | 4.96% |
| 0.5 | 0.90 | 2 | 0.05 | 2.20% |
| 1 | 1 | 1.25025 | 0.37 | 12.88% |
| 0.5 | 1 | 1.25025 | 0.11 | 4.76% |

The last two rows apply if **all** power meets the tighter restriction. The [unsteered nominal support](../../HDBLAST_RETURN_PATHS_20261227/launch.md) meets it since $10^{-8}+1.25 f<1.25025 f$. A smooth tail needs its own concentration estimate. The bounds assume stationary thermal modes at one temperature. They cannot be applied directly to a programmed, time-varying envelope or to a temperature chosen solely for a conservative capacity estimate.

## A work cycle behind the variational bound

There is an ideal local protocol corresponding to this lower bound. Assume one can isolate the depleted combination of the local returns at each frequency and copy inside $Q_c$. Grant a tunable Hamiltonian $\omega\hat n$ for this mode, occupation-preserving changes with an ideal external work buffer, and complete contact resets to an effectively infinite bath at $\Theta$. Ignore costs of mode capture, rotation, control, release and timing. These are extra assumptions.

1. Raise the gap to $(1+\lambda)\omega$ in isolation. The mean occupation $z=(1-t)m$ stays fixed and the mean cost in temperature units is $\lambda xz$.
2. Equilibrate at this gap. Lower the gap back to $\omega$ isothermally. In the quasistatic limit the mean work recovered in temperature units is
$$
 \int_1^{1+\lambda} x m(u x)\,du=\log Z(x)-\log Z((1+\lambda)x).
$$
3. Subtract the cost. The result is exactly $\lambda xtm-\psi_\lambda(x)$. A single fractional gap increase works across the cone. Some modes can consume net work, so it is the integrated balance that matters.

Even a staircase gives a bound on **mean work per batch**. Use 32 equal downward steps, preserving occupations on each isolated step and fully re-equilibrating at each new gap. The recovered work is the right-endpoint sum of the decreasing integrand above. Its shortfall is at most $(\lambda/32)xm$ per mode. The black power in $2f$ at $w=1$ is below $2.021J$. With $b\ge0.987$ and $\lambda=0.144$, subtracting $(0.144/32)\,2.021$ from the unrounded surplus bound leaves **over 5.22% of emitted energy** as mean work in this ideal protocol.

For example, with just one hot and one cold input, the return mode ends at its original thermal occupation. The bath supplies the emitted energy plus the net mean work by conservation. This protocol requires mode-dependent operations beyond passive scattering. Complete resets may take arbitrarily long. The argument does not bound throughput, work fluctuations, storage pressure, or the cost of maintaining a low-entropy work buffer in a cooling finite shell.

## How much reflection does a hot device need?

At frozen age $s=0.10001$ take $w=1$, $J<0.196$, $1350000\le\Theta\le1410000$, and the active set $2\le n\le N=1300000$, $0<q<1$. Assume higher degrees decouple. Denote full black power on this set by $W$. Every degree in the set propagates throughout $0.54\le x\le16$ since $N/d<0.54$. The sum of multiplicities is at least $N^3/3-1$. Thus
$$
 \frac WJ\ge
 \frac{C_U(N^3-3)}{J I_4 d^3}
 \left(I_1-0.54-\frac{17}{\exp(16)-1}\right)>122 .
$$
Here $C_U/d^3$ grows as $\Theta^2$, $xm\le1$ at low frequencies, and the high tail follows by bounding $1/(1-\exp(-x))$ by its value at 16. We use $I_1>1.64$ and $I_4<25.125$.

In $q\le2f$ the black power is at most $2f C_U(1+\epsilon)<2.021J$. For at least 90% of the emitted power to lie there, the **black-power weighted mean** of $t$ outside must satisfy
$$
 \langle t\rangle_{q>2f}\le \frac{0.1}{122-2.021}<0.000834 .
$$
With only the external input cold, the mean external power reflection in this tail must exceed **99.9166%**. If the tighter 98.7% concentration is required, the numerator drops to 0.013 and the reflection requirement exceeds **99.9891%**. A matched external port with all local terminations at $\Theta$ would radiate the full $W$ regardless of how well a selected input is filtered. A reflective two-port can avoid this failure.

Even a final matched attenuator at $\Theta$ with independent thermal noise and power loss $a$ changes $t$ to $(1-a)t+a$. A uniform $a\ge0.00084$ on the tail fails the bound even after retuning earlier stages. This tests a lossy element right at the output. A loss before a reflective filter or inside a feedback loop has a different transfer to the external port.

## Why a passive reset alone can fail over time

This separate test concerns a **history** with the [nominal unsteered normal stress and shell pressure law](../../HDBLAST_RETURN_PATHS_20261227/launch.md). In the $w=1$ phase the junction requires
$$
 V=V_*-B/3,\qquad V_*=\frac{1.8J\bar D}{6(A-3.6\Sigma)},\qquad
 A=\sqrt{1+1.8^2},\quad
 \bar D=\int_0^1 [1-\sqrt{1-q(v)^{2/3}}]\,dv ,
$$
where $B\ge0$ is internal radiation energy with pressure $B/3$, $V$ is stored work with pressure $-V$, and $q(v)=10^{-8}+f[v+(v^{1/3}+1-(1-v)^{1/3})/8]$. Any angular law matching the same total power and mean normal momentum gives the same $V_*$.

| Source age | $J$ below | Bound on $V_*$ |
|---:|---:|---:|
| 0.10001 | 0.196 | below 0.00002090 |
| 0.52 | 0.184 | above 0.00003975 |

If all depleted returns reset irreversibly, with **no** work conversion or other supply to $V$, then $V$ cannot rise. Even granting $B=0$ initially at the first epoch, that condition requires $B/J>0.000307$ at the second. With $B/J\le0.000201$ there, the required rise exceeds **0.00000652**. For comparison, if $B/J\le0.0000013$ there, $V$ must rise by more than $0.0000187$ between the epochs. A frozen match at one age alone imposes no such two-epoch requirement. Changed hardware stresses or additional energy supplies require a new junction balance. The calculation gives neither a converter nor a proof of dynamical feasibility.

Run **python3 -IB check.py** here. It uses rational arithmetic, the integral test for zeta tails and a positive exponential series. For the shell solution it brackets square roots on a $10^{-15}$ grid and bounds the exponential after degree 24 by adding twice the first omitted term to the upper sum (argument below 2). For $\bar D$ it uses monotone left and right sums over 20000 equal quantile cells with directed integer square and cube roots. Displayed decimals from the script are diagnostic. The inequalities are checked before conversion to floating point.

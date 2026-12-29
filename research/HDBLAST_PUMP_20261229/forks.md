# What expansion misses

[Independent evolution](forks.py) · [Endpoints](forks.csv) · [Fluctuations](noise.csv) · [Measurement model](probe.md)

Use the pump and field of the [coupled calculation](action.md) at radius 3.05. The drive has already ended. The unchanged trace and geometry evolve independently of the subsequent energy split at fixed total $H$. This statement is exact in the round semiclassical model as long as the trace stays below threshold. Extra forces from interactions, anisotropic stresses or reactivation could change it.

## Hold the entire initial count distribution fixed

The generation code evolves complex disk coordinates $z$ in the free frequency $n$ basis. As a check we switch to instantaneous number $N$, real squeeze amplitude $a=\omega Q-N-1/2$ and cross covariance $c$ per real oscillator. With $d=1-|z|^2$ the initial data are
$$
 Q=\frac{|1+z|^2}{2nd},\quad c=-\frac{\operatorname{Im}z}{d},\quad
 N=\frac{|(\omega-n)+(\omega+n)z|^2}{4n\omega d}.
$$
The independent solver integrates
$$
 N'=h a,\qquad a'=2\omega c+h(N+1/2),\qquad c'=-2\omega a,\qquad
 h=g^2xp/\omega^2.
$$
The pump feels $\Delta=\sum n^2(N+a)/\omega$. Check $N(N+1)-a^2-c^2$ and $H$ across the interval and compare the original endpoints against the full shell solver.

At fixed pure-state occupation the circle $a^2+c^2=N(N+1)$ preserves all count probabilities. Two phases make the initial power as positive or as negative as possible, using $a=\pm\operatorname{sign}(xp)\sqrt{N(N+1)}$, $c=0$ at every level. Inversion changes both $a,c$ to their negatives. These are controlled alternatives on a common slice. No physical phase preparation from the original launch is assumed.

| Source B, $g=10$, 256 levels | Initial power | Final energy | Share of $H$ |
|---|---:|---:|---:|
| Original | −4.080 | 2.9030 | 99.36% |
| Maximum initial power | 10.071 | 2.8189 | 96.48% |
| Minimum initial power | −11.814 | 1.5386 | 52.66% |
| Inverted | 2.336 | 2.7595 | 94.45% |

All four start at $E=2.87684$, $H=2.92177$. Maximizing the initial power leaves **less** energy at the endpoint than the original state. The original state initially returns energy to the pump. It gains energy overall. A one-way production rate misses both effects.

Dephasing removes $a,c$ in the initial number basis. A Gibbs state has $a=c=0$ with a Bose distribution matched to the same energy. Two further controls keep only total $H$ fixed. The vacuum control moves the original excitation into pump kinetic energy at fixed $x$ and sign of $p$. The quiet control sets $x=p=0$ and places $H$ in a thermal field. Both controls keep the subsequent geometry. Their field energies end at 2.4645 and 2.9218 in this example.

## What individual measurements might return

The [noise calculation](noise.py) uses the original pure state and treats the pump trajectory as a classical background after solving for its mean reaction. With the complex oscillator solution $u$ normalized in the initial vacuum, write $q=u a_{\rm in}+u^* a_{\rm in}^\dagger$. The coefficient of $a_{\rm in}^2$ in oscillator energy starts at $v_0=\omega\alpha\beta$ in the [detector convention](probe.py). Its change is
$$
 \delta v=\int_0^L g^2xp\,u^2\,d\eta .
$$
This follows by differentiating the Heisenberg energy. Acting on the input vacuum, only the constant and pair creation terms survive. The variance of the change operator equals $2\sum n^2|\delta v|^2$. It retains correlations between times. A pair of projective energy measurements with initial collapse is a different experiment. Reconstruct the final occupation from $N(N+1)=|v_0+\delta v|^2/\omega^2$. The two integration orders are 96 and 128. The final energy also follows independently from direct evolution.

For B at $g=10$, the mean quantum energy change after radius 3.05 is 0.02618 with standard deviation 2.455. The instantaneous power standard deviation there rises from 36.03 to 50.68 to 71.61 as the cutoff goes from 128 to 256 to 512. Its vacuum contribution has variance proportional to $\sum n^2/\omega^2$. The integrated change standard deviations are 2.4555, 2.4551 and 2.4555. This numerical stability is specific to the integrated quantity.

The probability of measuring vacuum is $\prod_n(1+N_n)^{-n^2/2}$. The joint parity restriction and $H<4$ permit at most one nonzero configuration at or below the mean total, a single pair at level one if $2\omega_1\le H$. Its probability is the vacuum probability times $N_1/[2(1+N_1)]$. At the B10 endpoint $2\omega_1>H$. Vacuum has probability 75.64%, and every nonzero outcome exceeds the mean total. Mean conservation never imposed a sharp cutoff on outcomes. The [quantum energy comparison](quantum.md) is a separate test that allows arbitrary energy spread.

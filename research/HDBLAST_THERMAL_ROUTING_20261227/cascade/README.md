# Equal branch fields from two loops in opposite orders

[Study](../README.md) · [Checks](check.py) · [Single-stage response](../coherence/README.md) · [Earlier shared input](../../HDBLAST_RETURN_PATHS_20261227/shared.md)

**A fixed passive network can match the two branch fields for every shared input, including an unpredictable thermal wave.** Split the wave equally. On one arm send it through the slow loop and then the fast one. On the other arm use the fast loop followed by the slow one. Combine the two outward fields at a balanced splitter. In the ideal equations all transmitted signal exits the common port. The difference port is dark even during turn-on.

The extra stages cost energy and change the common waveform. The construction gives each arm both lifetimes, so it only applies if front-end memory is allowed. It would fail a requirement that each arm contain just its original resonator. It also assumes independent copies of the hardware with identical responses, direction-preserving routing, zero incoming fields on auxiliary ports and no returning field from later stages. In quantum language the cancellation concerns the contribution of the hot input to normally ordered signal power. It does not suppress vacuum fluctuations or noise emitted by a warm device.

## Why the phase cancels

At a fixed spherical harmonic and copy let the causal scalar operators $U_A,U_B$ map the fresh field to the transmitted field for the [short loops](../../HDBLAST_RETURN_PATHS_20261227/launch.md). Take the energy lifetimes $T_A=0.00016$, $T_B=0.00032$, common center $\Omega=1000$, flight $\Delta=2\times10^{-10}$ and amplitude retention $\lambda=0.9999$. Time is source proper time with the anti-de Sitter radius and light speed set to one. No control varies with time. The input $p$ reaches the two final ports as
$$
 y_+=\tfrac12(U_A U_B+U_B U_A)p,\qquad
 y_-=\tfrac12(U_A U_B-U_B U_A)p .
$$
Since the two operators are scalar convolutions, $y_+=U_AU_Bp$ and $y_-=0$. This holds from empty with a common zero extension into the past. It needs no measurement of $p$, and splitting a single random field does not double its power. If the only observable is the common port, the transfer is identical to putting the two stages in series once. Unequal initial fields, time-varying or matrix-valued controls, interstage reflections or distinct noise in the two arms can spoil commutation.

For a general input covariance $K$ the common signal covariance is $U_AU_B K (U_AU_B)^\dagger$. Thus phase cancellation does not imply that $K$ is unchanged. In particular a stationary spectrum is multiplied by the power transmission below.

## What is paid for each stage

Use the Laplace variable $s$, with $s=i\omega$ on the frequency axis. Define
$$
 \gamma_i=2.5/T_i,\quad m_i=\frac{\gamma_i}{s+\gamma_i-i\Omega},\quad
 P=1-\lambda e^{-s\Delta},\qquad
 U_i=\frac{1}{1+2.5m_i+(30.25-27.5m_i)P}.
$$
This follows by inverting the outward row with its fixed mixer. The arbitrary sign of each outward port cancels across two stages. Equivalently the open row is passive and causal, and the loop multiplier in its internal feedback series has modulus at most $\lambda c<1$ on the closed right half-plane, with mixer coefficient $c=11/(5\sqrt5)$. This gives a bounded analytic response. The single-stage energy equation, including the unused mixer port and attenuation, gives $g_i=|U_i|^2\le1$ on the frequency axis.

At each frequency the return power per transmitted power is $R_i=|5.5-5m_i|^2=30.25-30|m_i|^2$. In steady state the stored energy per unit **stage input power** is
$$
 E_i=g_i(T_i|m_i|^2+\Delta R_i).
$$
Both the row and its line contribute. Also $g_i[1+(1-\lambda^2)R_i]\le1$, since the dump has nonnegative power. As $\Delta\le T_i(1-\lambda^2)$, $E_i\le T_i$. Adding both half-input arms gives the power ratio $G$ and stored energy per incident power $E$,
$$
 G=g_Ag_B,\qquad
 E=\tfrac12[(1+g_B)E_A+(1+g_A)E_B]\le E_A+E_B\le0.00048 .
$$
The input refers to the wave just before the first splitter. At a stationary frequency the total unused power fraction is $1-G$. All returned energy is assumed to stay on the shell. The original pressure comparison assumes a third of its stored energy density as surface pressure, and neglects the stress and heat of the hardware.

## Uniform and thermally averaged bounds

For any $\omega>0$, set $x=\omega/\Theta$ when temperature $\Theta$ is specified. By the [single-stage inequality](../coherence/README.md) and $|m_i|^2\le(\gamma_i^2+\Omega^2)/\omega^2$,
$$
 1-G\le\sum_{i=A,B}\left[0.00606+945.313(\omega\Delta)^2+
      11.25\frac{\gamma_i^2+\Omega^2}{\omega^2}\right],\qquad
 E\le60.5\Delta+\sum_{i=A,B}T_i\frac{\gamma_i^2+\Omega^2}{\omega^2}.
$$
The first inequality uses $1-g_Ag_B\le(1-g_A)+(1-g_B)$. For the second one can multiply through the denominator of $m_i$ and complete a square.

A direct bound on a band $[L,H]$ inside $[680000,22560000]$ uses $\mu=\gamma_i/(L-\Omega)$, $D=H\Delta$, $a=1-\lambda+D^2/2$. Then
$$
 0<\operatorname{Re}(1/U_i)\le 1+2.5\mu^2+30.25a,\qquad
 |\operatorname{Im}(1/U_i)|\le\max(2.5\mu,30.25D).
$$
Indeed $m_i$ has nonnegative real part at most $\mu^2$ and negative imaginary part, whereas both parts of $P$ are nonnegative. In the real part the subtracted product has nonnegative real part and the possible negative term is no worse than $-27.5D\mu$. In the imaginary part the two contributions $(2.5-27.5\operatorname{Re}P)\operatorname{Im}m_i$ and $(30.25-27.5\operatorname{Re}m_i)\operatorname{Im}P$ have opposite signs. Splitting at 4000000 gives **$G>0.951$ and $E<1.4\times10^{-7}$** per input throughout the band.

At each $q=\sin^3\theta\in[10^{-8},1]$ use the uncut thermal weights of the [companion calculation](../coherence/README.md) for all degrees $n-1$, $n\ge2$, with $\omega_n=\sqrt{n^2-1}/(1.8q^{1/3})$. In the temperature ranges below, $\langle x^2\rangle<29.4$ and $\langle x^{-2}\rangle<0.097$. Direct averaging gives the following bounds, with each denominator the original discrete hot power at that $q$.

| Temperature range | Mean transmitted fraction above | Stored energy per power below |
|---|---:|---:|
| 680000 to 1410000 | 0.9827 | $2.45\times10^{-8}$ |
| 1350000 to 1410000 | 0.98327 | $1.525\times10^{-8}$ |

A passive upstream mask of power gain at most one cannot increase the **absolute** loss or stored energy of these stages relative to the original unfiltered input. The transmitted fraction relative to that input can of course fall. The mask's own storage must be counted separately.

### A reference test for the angular target

Consider the [earlier source functions](../../HDBLAST_RETURN_PATHS_20261227/launch.md) at any one frozen age through 0.8. Write $C=800(\Sigma/\Sigma_r)^{5/2}$, $l=0.997-0.24(1-w)$ and use $\Theta=10^6\sqrt{l\Sigma/\Sigma_r}$. The discrete incident power per $dq$ exceeds $0.99979 C l^{5/2}$. The two-stage output thus exceeds $0.9824 C l^{5/2}$. To match the target $F=Cw/(1.01G_{\rm beam}')$, it would suffice to admit less than 90% of the hot power at each direction, uniformly across its spectrum. Here $G_{\rm beam}'\ge1.1322$ is the beam quantile derivative, a different quantity from transmission $G$. Use $l^{5/2}\ge1-2.5(1-l)$ and compare affine bounds at $w=0,1$. With this ideal aperture the two loops per arm store less than $2.5\times10^{-8}J$ after angular integration, where $J$ is total emitted power. This is comfortably below the [prior reserve and temperature bound](../../HDBLAST_RETURN_PATHS_20261227/launch.md). The two equal final branch fields would provide the target normal stress.

This comparison grants the angular aperture. At fixed $n$, direction changes with frequency. A distinct gain for every $q$ is therefore a filter specification, not a causal implementation. In particular an exact stopband and nonzero passband in the same scalar time channel are incompatible with a bounded analytic transfer. These frozen estimates do not bound stored energy throughout a changing launch.

## Why an undistorted copy is a stronger requirement

Take a single hot temporal port at fixed degree and copy. Assume the transfer from here to the observed common port is a causal time-invariant contraction in the power norm **over the entire frequency axis**. Allow arbitrary causal contractive preprocessing and recombination, with each path traversing either one prescribed loop or both, and no bypass or additional feedback across the stages. Write $N=1$ or $2$ for these cases. Then the scalar transfer $H(s)$ satisfies
$$
 |H(s)|\le\max_i|U_i(s)|^N\le1,\qquad \operatorname{Re}s>0.
$$
For the two-stage case each arm has one copy of each loop. These inequalities use the induced norm of the diagonal path operator, and the usual bounded analytic extension of contractive temporal ports. They may fail for devices that are passive only on selected propagating modes or have a different out-of-band response.

Suppose $H(i\omega)$ agrees with $k e^{-i\omega\tau}$ on a nonzero interval, $0\le k\le1$, $\tau\ge0$. The error is bounded and analytic on the right half-plane. For any interior point map the disk center to that point. Jensen's inequality for the logarithm of the modulus gives an upper bound by the mean log boundary modulus. For bounded analytic functions this follows by taking circular means up to radius one, using almost everywhere radial limits and Fatou's lemma on the nonnegative log deficit from the upper bound. Vanishing on an arc of positive measure forces the error to vanish throughout. The same argument excludes a hard stopband for any nonzero transfer.

At $\omega=(2j+1)\pi/\Delta$ with $j\to\infty$, $m_i\to0$ and $P=1+\lambda$. Thus
$$
 k\le [1+30.25(1+\lambda)]^{-N}.
$$
The bounds are below 0.01627 and 0.000265 respectively. This is an all-frequency consequence of demanding exact **complex** gain up to a pure delay. It does not constrain amplitude ripple alone, and applying this asymptotic test to real hardware would require knowledge of its response far outside the thermal band.

### Approximation on a finite band

At $n=120000$ the interval $2\times10^6\le\omega\le22\times10^6$ lies inside the cone at age 0.10001 since $10^{-8}<q(\omega)<0.00005$. Suppose the target is $0.97e^{-i\omega\tau}$ with $0\le\tau\le2\times10^{-10}$. Write $\epsilon$ for an upper bound on the absolute complex error throughout that band. Its magnitude outside is at most two. At $s_*=10^7+i(12\times10^6)$, the band maps to half the unit circle under the disk map centered there, since its half-width equals $\operatorname{Re}s_*$. Applying the same log inequality gives
$$
 |H(s_*)-0.97e^{-s_*\tau}|\le\sqrt{2\epsilon}.
$$
At this point $\operatorname{Re}P\ge1-\lambda/(1+10^7\Delta)$, $|P|\le1-\lambda+16\times10^6\Delta$ by integration of the exponential, and $|m_i|\le15625/10^7$. Hence $\operatorname{Re}(1/U_i)>1.063$. The reverse triangle inequality requires
$$
 \sqrt{2\epsilon}\ge 0.97(1-10^7\tau)-1/1.063^N .
$$
Consequently **$\epsilon>0.00035$ for one stage and $\epsilon>0.0034$ for two**. This test concerns a specified field target, degree and short latency. The undistorted copy is optional. Exact agreement between arms is compatible with distortion common to both.

## Reproduction

Run **python3 -IB check.py**. The rational checks use the thermal moment bounds from the companion calculation. An independent discrete test integrates each original open row by the implicit midpoint method with one step per flight, using its own delayed return, and drives both orderings with the same 32768 complex Gaussian samples. The single-stage outputs differ. The two orderings agree within $10^{-11}$ in maximum absolute field error and each discrete energy balance closes within $10^{-11}$ of its incident energy. This tests commutation and passive accounting for a discretized network with an arbitrary drive. The sample sequence is not a simulation of the physical thermal spectrum.

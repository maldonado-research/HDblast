# Can a zero-work switch fit on the shell?

[Study](../README.md) · [Thermal split](../split/split.md) · [Exact arithmetic](switch.py) · [Earlier tracking study](../../HDBLAST_POSITIVE_TRACKING_20261227/README.md)

An isolated pair of equal-frequency oscillators can implement the required power split at zero mean drive work. **A bank that holds each output cohort for a common mixing time fails the shell pressure test at the longer storage setting** under the inventory assumptions below. Both statements concern an ideal model. All times use emitter proper time in units of the anti-de Sitter radius with light speed one.

## Why multiplying traveling amplitudes is delicate

Suppose a time-local real rotation multiplies two traveling annihilation amplitudes and must map **every** incoming signal above angular frequency $\omega_{\min}$ to positive frequencies. Test a single input with a tone arbitrarily close to the lower edge, or use packets approaching that tone. Each multiplier must lack frequencies below $-\omega_{\min}$. Reality supplies the opposite bound. A bounded multiplier with this compact Fourier support is analytic, so one that is constant over a prelaunch interval stays constant. This excludes a localized switch of this type. For periodic controls even without a flat interval, $z=\cos\theta+i\sin\theta$ is a finite Fourier sum of modulus one. Two distinct extreme harmonics would give a nonzero outer harmonic in $|z|^2$ from their product alone. Only a single harmonic survives.

This argument permits other scattering laws with memory, additional channels or mixing with creation operators. Energy conservation also depends on the field variable. In a classical one-dimensional wave test with flux proportional to squared time derivative, rotating $(x,0)$ to $(x\cos\theta,x\sin\theta)$ gives total flux $|x'|^2+|\theta'|^2|x|^2$. The second term needs an energy source. In the shell problem, at fixed harmonic degree the direction coordinate scales as $q\propto\omega^{-3}$. Frequency conversion can affect the outgoing angles.

## An isolated gate with positive frequencies

Assume a thermal oscillator $a$ and vacuum oscillator $b$ already prepared on the surface. Give them the same carrier $\omega$ and spherical labels. With $\hbar=1$, take
$$
 H=\omega N+\lambda(s)X,\quad N=a^\dagger a+b^\dagger b,\quad
 X=a^\dagger b+b^\dagger a .
$$
The symmetric and antisymmetric oscillators have frequencies $\omega\pm\lambda$. Require $|\lambda|<\omega$ during the gate. Since $[N,X]=0$, a pulse of duration $\Delta$ and area $\theta=\int\lambda\,ds$ gives the exact Heisenberg transformation
$$
 \begin{pmatrix}a_f\\b_f\end{pmatrix}
 =e^{-i\omega\Delta}
 \begin{pmatrix}\cos\theta&-i\sin\theta\\-i\sin\theta&\cos\theta\end{pmatrix}
 \begin{pmatrix}a_i\\b_i\end{pmatrix}.
$$
Rephase the second mode by $b\mapsto ib$ at input and output to recover the real rotation up to the common carrier phase. With initial mean occupation $m$, the delivered and locally returned energies are $t\omega m$ and $(1-t)\omega m$, with $t=\sin^2\theta$. The local return can be correlated with the delivered state. Use the marginal entropy accounting in the [thermal split](../split/split.md). The mean drive power $\lambda'\langle X\rangle$ vanishes because the input has no cross coherence and $X$ is conserved. Even with initial coherence the integrated work is zero for a pulse starting and ending at zero coupling.

Every requested $t<0.932$ permits $\theta=\arcsin\sqrt t<1.31$. For example, use $\Delta=10^{-5}$, a flat plateau with a rising $\sin^2$ quarter-cycle on the first 2% and its reversal on the last 2%. The area is $0.98\Delta$ times peak coupling, so the peak stays below $133674<136000\le\omega$. This pulse acts on preloaded modes. Coupling to traveling waves, resetting modes, drive hardware, timing errors and switching noise require further analysis.

## A pressure test of a common holding time

Keep the [corrected launch](../../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md) with shorter lifetime $\tau=0.00016$, and allow the [causal average](../../HDBLAST_POSITIVE_TRACKING_20261227/smooth/smooth.md) of any width up to $10^{-5}$, including the original unsmoothed limit. Require the specified smoothed power and normal stress. Assume the two exponential stores remain present with their assigned pressures. Count the hot and cold gates as **additional** surface energy $C$, with isotropic pressure $C/3$, drawn from the same total $\tilde\Sigma$. No external face receives the unused output. Each independent pair holds its full energy until its handoff to the stores. Require a common gate duration across the populated channels feeding the stores at each handoff age, allowing different durations at different ages.

### What the junction permits

At $s_*=0.10001$ all sampled ages lie at full power. Use the notation of the pressure proof, $d$ for the target cosine deficit, $R=5\times10^{-6}$ and brackets for causal averaging. The output equals the target before steering. The junction and $V\ge R$ give
$$
 \tilde V_*=\tilde K(\langle Jd\rangle+8\,{\rm Var}(\Sigma)),\qquad
 V=\tilde V_*-\tau\tilde J/2-C/3,\qquad
 C/\tilde J\le 3(\tilde V_*/\tilde J-R/\tilde J-\tau/2).
$$
For $0.10\le s\le0.100014$ direct bounds on the analytic launch give $0.1958<J<0.19582$, $K<0.219703$, $J'>0$ and $f(0.10)>5\times10^{-5}$. The bound on $K$ also holds at the averaged density. At age $0.10$, the earlier angular integral gives $d<0.00048561608106$. Since $\ell$ is fixed, $f'/f<3.84$ and $qD'/D=(2-D)/(3(1-D))<0.67$ for $D=1-\sqrt{1-q^{2/3}}<0.0071$, the largest sampled $d$ is at most this bound divided by $1-0.67(3.84)10^{-5}$. Also $\operatorname{Var}(\Sigma)\le(0.205\times10^{-5})^2$. Together they give
$$
 \boxed{C(s_*)/\tilde J(s_*)<3.50\times10^{-6}.}
$$

### What the slow channels require

For every handoff age in $[s_*,s_*+4\times10^{-6}]$ take the central angular interval $q=10^{-8}+y f(0.10)$ with $|y-0.625|\le0.0001$. All sampled ages lie between 0.10 and 0.100014. Throughout, $f(0.10)/f(s)>0.9999$, and $G(u)=(q-\ell)/f(s)$ gives $0.49<u<0.51$ since $G(1/2)=0.625$ and $G'\ge1$. Hence $G'\le7/6$, $|G''|<0.12$. Before steering the inverse feed needs no clipping. Using the [input formula](../../HDBLAST_POSITIVE_TRACKING_20261227/capacity/capacity.md) with $w=1$, $r=0$ and either residence time $T\le0.00032$ gives
$$
 \frac fJ (F+T\partial_s F)
 \ge \frac67(1-T(3.84+2.56))-T(3.84)(1.25)(0.12)>0.85.
$$
Each branch takes half the feed. To overestimate the available thermal current at handoff, use the original selector's source bound $U\le\Sigma(0.10)$ and the [all-degree bound](../../HDBLAST_THERMAL_BANDS_20261226/modes.md) $E<25.2$ with $I_4>24$. This uses the prescribed population at handoff. Counting $C$ separately lowers the available material density at fixed junction. The full continuum at this upper temperature supplies $1.01J(0.10)/f(0.10)$ per $dq$. Thus the common transmission within each class must satisfy
$$
 t>\frac{24(0.85)(0.9999)(0.1958)}{2(25.2)(1.01)(0.19582)}>0.40 .
$$
Here $q^{1/3}>0.03$. The consecutive carriers $\sqrt{n^2-1}/(1.8q^{1/3})$ for $n\ge2$ are spaced by less than $2/(1.8\times0.03)<1000$. The odd interval therefore has an occupied carrier between 136000 and 137000. The fixed passband and uniform split matter even though this carrier has little thermal weight. Achieving its split needs $|\theta|\ge\sqrt{t}>0.63$ and thus a common holding time greater than $0.63/137000>4.5\times10^{-6}$.

All cohorts handed off during the next $4\times10^{-6}$ are consequently already in the gates at $s_*$. Even counting only their eventual admitted energy, their simultaneous inventory satisfies
$$
 \frac{C(s_*)}{\tilde J(s_*)}\ge
 \frac{1}{\tilde J(s_*)}\int_{s_*}^{s_*+4\times10^{-6}}
   (\tilde J+3\tau\tilde J'/2)\,ds
 >4\times10^{-6}\frac{0.1958}{0.19582}>3.99\times10^{-6}.
$$
This contradicts the pressure allowance. The test is conditional on the prescribed split, output, shared timing and separate inventory law. Frequency-dependent holding times, a different active band, sharing the material modes, or another surface pressure law all change the test. It gives no exclusion for the shorter setting $\tau=0.00010$.

Run **python3 -IB switch.py** in this directory. The exact inequalities reuse the cited angular integral and harmonic bounds. The script encloses the launch density directly from the formula at effective ages 0.05 through 0.050014, using integer square roots and an exponential series with a geometric remainder bound.

[Removing the slowest carriers changes the result](cutoff.md). The modified bank fits the pressure budget under a programmed preparation assumption.

# Energy left after the pulse

[Overview](README.md) · [Interactive comparison](../../site/transfer/index.html) · [Momentum model](shell.md) · [Checks](resonant.py)

Two donors can each turn into a boson and a fermion. Two such fermions can scatter into other species and return. Does opening this channel allow more of the original donor energy to remain in the outgoing particles after the interaction ends?

**Yes for some couplings and pulse durations, and no for others.** There is a regime with strictly greater mean energy transfer, averaged over many pulse durations, at zero net switching work. The result is for coherent, reversible conversion. A distribution of preparation times or couplings matters. Nothing in the calculation forces the final particles to thermalize.

## 1. An exactly energy-matched subspace

Take one incoming donor in each of two distinct families. All daughter modes are initially empty. Use states $0,1,1',2,d$, meaning no conversion, either one conversion, both conversions, or both conversions with the fermions redirected. The count $N$ has diagonal $(0,1,1,2,2)$. Assign each donor free energy $E$ and the products of each decay the same combined energy. Require the two redirected fermions together to match the two original fermions in energy. Thus $H_0=2E I$ in this subspace, and the free energy in daughters (including the bosons) is $E N$. A [finite-grid realization](shell.md) explains why these conditions are restrictive.

Use a common nonnegative envelope $g(t)$ with zero initial and final values, for instance $\sin^2(\pi t/T)$ on $[0,T]$ and zero outside. The full generator is $H_0+g(t)V$. In units with $\hbar=1$, write $x=\int g(t)dt$ with the coupling unit included in the envelope. The dimensionless real matrix in the ordered groups $(0,2)$ and $(1,1',d)$ is

$$
 V=\begin{pmatrix}0&C\\ C^T&0\end{pmatrix},\qquad
 C=\begin{pmatrix}u&v&0\\v&u&\ell\end{pmatrix}.
$$

Here $u,v>0$ are conversion strengths and $\ell\ge0$ the scattering strength. Both inverse processes are included. Free phases drop out and the propagator is $\exp(-ixV)$. Since $\langle V\rangle$ is conserved and initially zero, external power $\dot g\langle V\rangle$ vanishes throughout. After switch-off the daughter energy stays fixed. Its fraction of the initial energy is $\langle N\rangle/2$.

## 2. Equal conversion strengths

Take $u=v=1$. Only the symmetric one-pair state couples, so the active chain has three successive links $\sqrt2,\sqrt2,\ell$. Set

$$
 L=\ell^2,\quad D=\sqrt{16+L^2},\quad z_\pm=(4+L\pm D)/2,
 \quad\omega_\pm=\sqrt{z_\pm},\quad p_\pm=(1\mp L/D)/2 .
$$

These are the two eigenvalues of $CC^T$ and the weights of the starting state in their eigenspaces. If $a_0$ is the amplitude of no conversion and $-ia_1$ that of the symmetric one-pair state, the first evolution equation gives $a_1=-a'_0/\sqrt2$. Thus

$$
 a_0=\sum_\pm p_\pm\cos(\omega_\pm x),\qquad
 a_1=\sum_\pm p_\pm\omega_\pm\sin(\omega_\pm x)/\sqrt2,\qquad
 \langle N\rangle=2-2a_0^2-a_1^2 .
$$

Without scattering this reduces to $2\sin^2x$. At short exposure the change is $-2\ell^2 x^6/45+O(x^8)$, in agreement with the [previous interference calculation](../HDBLAST_WINDOW_20261215/scattering.md) with squared scattering matrix element $4\ell^2$. At $\ell=1$, the retained fraction reaches about 87.79% at $x=\pi$ when the unscattered system has returned to zero. At $3\pi/2$ the comparison reverses to 8.83% versus 100%. Choosing only the first time would overstate the evidence.

### Averages over complete experiments

Vary the duration of a **finished** pulse so $x$ is uniform on $[0,X]$. This is an ensemble of runs measured after switch-off. It is distinct from waiting longer after any one pulse. Use $\operatorname{sinc}(z)=\sin(z)/z$ with value one at zero. Expanding products gives the exact finite mean

$$
 \overline N_X=N_\infty-\sum_\pm p_\pm^2(1-z_\pm/4)\operatorname{sinc}(2\omega_\pm X)
 -2p_+p_-\sum_{\sigma=\pm1}
 (1-\sigma\omega_+\omega_-/4)
 \operatorname{sinc}((\omega_++\sigma\omega_-)X),
$$

where $N_\infty=2-\sum p_\pm^2(1+z_\pm/4)$ for $\ell>0$. For zero scattering use $1-\operatorname{sinc}(2X)$ directly. For fixed $\ell>0$ all displayed frequencies are nonzero. Taking $X\to\infty$ gives

$$
 \boxed{\displaystyle
 \lim_{X\to\infty}\frac{\overline N_X}{2}
 =\frac12+\frac{(4-L)(L+2)}{4(L^2+16)} .}
$$

At $\ell=1$ the long mean is $43/68$ or **63.24%**, against 50% without scattering. Already at $X=20\pi$ the two means are approximately 63.38% and 50%. The long mean is enhanced for $0<\ell<2$, equal at two, and suppressed above two. Its maximum occurs at $L=4\sqrt{10}-12$, from differentiating the rational function. At very strong scattering it tends to 25%. Rapid redirection can inhibit the creation of the second pair.

## 3. Why arbitrarily weak scattering needs a long time

For fixed $X$, the effect vanishes as $\ell\to0$. Taking the long-duration average first and then reducing $\ell$ to zero instead gives a retained fraction of $5/8$. The small frequency $\omega_-\sim\ell/\sqrt2$ controls this distinction. If $X\to\infty$ and $\ell\to0$ together with $\ell X\to\tau\ge0$, only the term oscillating at $2\omega_-$ can stay in the finite mean. Hence

$$
 \boxed{\displaystyle
 \lim\frac{\overline N_X}{2}=\frac58-\frac18\operatorname{sinc}(\sqrt2\,\tau).}
$$

For example, at $\tau=3\pi/(2\sqrt2)$ this gives $5/8+1/(12\pi)$ or about 65.15%. Matching the duration range to the slow frequency can exceed the best fixed-strength infinite-duration mean. This limit requires coherent evolution for progressively longer times.

## 4. Unequal donors and a test of robustness

Write $s=u^2+v^2$, $b=2uv$ and $R^2=L^2+4b^2$. At $\ell>0$, $CC^T$ has distinct positive eigenvalues $s+L/2\pm R/2$ with weights $(1\mp L/R)/2$ on the input. The total probability on the three states in the second group $(1,1',d)$ averages to $1/2$ since the sine squares average to a half. The mean probability on state $2$ is $b^2/R^2$. State $d$ receives only from state $2$, with amplitude proportional to $\ell$ times its integrated amplitude. Its mean probability is therefore

$$
 \overline P_d=\frac{Lb^2(2s+L)}{2R^2(s^2+sL-b^2)} .
$$

The long mean count is $1/2+2b^2/R^2+\overline P_d$. Without scattering the count is $\sin^2(ux)+\sin^2(vx)$, with long mean one. Subtraction and factorization give

$$
 \overline N_\infty-1=
 \frac{L(s+L)(2b^2-Ls)}{2(L^2+4b^2)(s^2+sL-b^2)} .
$$

The gain therefore survives unequal conversion rates when $\ell^2<8u^2v^2/(u^2+v^2)$ and $\ell>0$. But for fixed $u\ne v$ the long mean tends to one as $\ell\to0$. The finite excess at arbitrarily small positive scattering in the equal case depends on degeneracy. In a continuum of independently varying couplings, the exact equality line may have zero probability.

All results above use selected modes and initial donors. Neither the uniform exposure ensemble nor the equality of donor energies is inferred from a cosmological observation.

## 5. How closely must the conversion strengths match?

Take $u,v\to1$ while $X\to\infty$, $(u-v)X\to d$ and $\ell X\to\tau$. These limits compare experiments with successively wider duration ranges. Let $\nu_\pm^2=s+L/2\pm R/2$. Then $\nu_+\to2$ and
$$
 X^2\nu_-^2=X^2[(u-v)^2(u+v)^2+sL]/\nu_+^2\longrightarrow h^2=d^2+\tau^2/2 .
$$
The amplitude of state $2$ is $(b/R)[\cos(\nu_+x)-\cos(\nu_-x)]$. The corresponding amplitude of state labeled $d$ is
$$
 -i\ell(b/R)\,[\sin(\nu_+ x)/\nu_+-\sin(\nu_- x)/\nu_-] .
$$
In $\langle N\rangle=1-P_0+P_2+P_d$, the first two probabilities cancel on average in the limit. Their difference reduces up to a uniformly vanishing error to $\cos(\nu_+x)\cos(\nu_-x)$, whose average vanishes. In $P_d$ retain only the slow term and average over $x/X$ from zero to one. This gives
$$
 \lim\frac{\overline N_X}{2}=\frac12+
 \frac{\tau^2}{16h^2}\,[1-\operatorname{sinc}(2h)] .
$$
At $h=0$ take the continuous value $1/2$. For each slow frequency scale $h$, the prefactor is largest at $d=0$. Thus the conversion strengths have to match to within a scale set by the scattering and observation range for the largest gain.

For equal strengths the limiting best uniform mean over a single choice of $\ell$ for each range $[0,X]$ is
$$
 \lim_{X\to\infty}\sup_{\ell\ge0}\frac{\overline N_X}{2}
 =\frac58-\frac{\cos z_*}{8}\simeq 0.65215,\qquad
 \tan z_*=z_*,\quad \pi<z_*<3\pi/2.
$$
Indeed a minimizing argument for sinc must be on the first negative lobe since every later negative lobe has magnitude at most $1/(3\pi)$, smaller than the magnitude at $3\pi/2$. Differentiating on that first lobe gives $z_*$. Choose $\ell=z_*/(\sqrt2 X)$ to attain the limit. For the upper bound take a subsequence of nearly optimal couplings with limit in $[0,\infty]$. Positive finite limits are bounded by the fixed-strength maximum $(7+\sqrt{10})/16$. Infinite coupling gives $1/4$ since the slow frequency tends to $\sqrt2$ and all coefficients in the finite mean stay bounded. At zero coupling limit take a further subsequence on which $\ell X$ converges, allowing infinity. Section 3 then applies, with $5/8$ at infinity. This optimization assumes one common pulse shape and a uniform range of exposures. A deliberately chosen single duration can do better.

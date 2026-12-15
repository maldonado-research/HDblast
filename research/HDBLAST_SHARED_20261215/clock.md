# Can one clock drive 2,000 resonant rotations?

[Study guide](README.md) · [Rational checks](clock.py) · [Earlier single pulse](../HDBLAST_UNITARY_20261215/autonomous.md)

For $N=1000$ donors, a single moving quantum clock can drive the conversion and transfer sequence with a **static, bounded-below Hamiltonian**. At a specified final time, the error in the probability of **any** internal measurement event is below $10^{-8}$ for a clock of mean energy between 32 and 32.0000023. This holds for every donor filling $f$ and transfer probability $s$ in $[0,1]$. The clock itself is within $0.000099$ in trace distance of its freely evolved state.

This is an existence test in an exactly resonant model. It requires a prepared clock, a spatially programmed array of interactions, and fresh donor and sink modes. It does not establish a physical origin for those resources or an exactly reusable clock.

## 1. A spatial sequence

Write $a_j$ for the donor fermion, $d_j$ for the sink fermion, $\ell$ for the shared fermion and $b$ for the shared boson. The initial sinks and shared modes are empty and each donor is independently occupied with probability $f$. The ordered angle generators are

$$
 G_{2j-1}=\frac{\pi}{64}(a_j\ell^\dagger b^\dagger+\mathrm{h.c.}),\qquad
 G_{2j}=i\arcsin(\sqrt{s})(d_j^\dagger\ell-\ell^\dagger d_j),
 \qquad 1\le j\le N .
$$

The free donor energy $E=0.5$ equals the sum of the two shared energies and the sink has the energy of $\ell$. Thus the free internal Hamiltonian commutes with every generator. We remove its unitary evolution throughout and restore the same free phases on both sides of the comparison.

With boson count $m$ and fermion occupations $n$, the invariant subspace

$$
 m=n_\ell+\sum_j n_{d_j},\qquad m+\sum_j n_{a_j}\le N
$$

is finite dimensional. The conversion couples disjoint pairs of basis states with matrix element of modulus $(\pi/64)\sqrt{m+1}$ on the lower rung. There $m+1\le N$. Transfer also consists of disjoint two-state blocks, so all $\|G_i\|\le\pi/2$. Phases from fermion ordering do not change these bounds.

Take $U=98.063729575674$ and define $h(x)=(2/U)\sin^2(\pi x/U)$ on $[0,U]$, zero elsewhere. Its integral is one. For a clock coordinate $q\in\mathbb R$, let

$$
 B(q)=\sum_{i=1}^{2N}h(q-(i-1)U)G_i,\qquad
 P=-i\partial_q,\qquad H=|P|+B(q).
$$

Only one profile is active at a time at a given position. Hence $\|B\|\le a=\pi/U$ and $H$ is self-adjoint on the domain of $|P|$, bounded below by $-a$ on the stated subspace. The nonlocal clock dispersion $|P|$ is an assumption.

## 2. The translating reference

Use a pure internal input $v$ of norm one. An idle ancillary system may purify the Bernoulli mixture. Put $L=4U$, $T=2NU+L$, and

$$
 \chi(x)=A\sin^4(\pi(x+L)/L)\,\mathbf 1_{[-L,0]}(x),
 \qquad A=\sqrt{128/(35L)}.
$$

Start the actual evolution $\Psi$ at $e^{iKq}\chi(q)v$, with $K>0$. Compare it with the evolution $\Phi$ of the same input under $P+B$, a mathematical reference with no lower energy bound. Let $iW'(q)=B(q)W(q)$ with $W=I$ to the left of the array. Then

$$
 \Phi(t,q)=e^{iK(q-t)}\chi(q-t)W(q)v,\qquad
 W(q)=W_* = e^{-iG_{2N}}\cdots e^{-iG_1}\ \text{for }q\ge 2NU.
$$

Direct substitution proves the evolution formula. At $T$ the reference is a product of the translated clock and the **full** internal state $W_*v$. No intermediate measurement or reset is needed.

## 3. Fourier tails at the profile boundaries

Put $Q=|P|-P\ge0$. For any constant $\|w\|\le1$ let $F(q)=\chi(q-t)W(q)w$. We need uniform bounds on the two norms

$$
 \|Qe^{iKq}F\|\le r,\qquad \|Q^{1/2}e^{iKq}F\|^2\le d.
$$

Write $c_0=1$. Expanding the two nonconstant harmonics of $\sin^4$ gives

$$
 c_j=\|\chi^{(j)}\|_2=(\pi/L)^j
 \sqrt{(16\cdot 2^{2j}+4^{2j})/35},\qquad 1\le j\le4 .
$$

The zero extension is $C^3$. The interior bounds on $B,B',B'',B'''$ are $a,a^2,2a^3,4a^4$. Differentiating the equation for $W$ bounds its derivatives through order four on each open interval by

$$
 (b_0,b_1,b_2,b_3,b_4)=(1,a,2a^2,6a^3,22a^4).
$$

Thus $C_j=\sum_{i=0}^j\binom ji c_i b_{j-i}$ bounds the piecewise $L^2$ derivative norms of $F$. In particular $C_3<0.000303$, $C_4<0.000037$.

The fourth **distributional** derivative needs an extra term. Since $B$ is $C^1$, $W$ is $C^2$ and the only jumps in $F'''$ come from $-i\chi(q-t)[B'']W(q)w$ at profile boundaries. Each jump in $B''$ has norm at most $4a^3$. The sum of $\chi(jU-t)$ over the full integer lattice equals $3A/2$, by summing four equally spaced samples of $\sin^4$ over one period. Consequently

$$
 F^{(4)}=R+\sum_j u_j\,\delta_{jU},\qquad
 \|R\|_2\le C_4,\qquad \sum_j\|u_j\|\le J=6Aa^3<0.0000191.
$$

Use the unitary Fourier transform. On the negative-momentum part of the modulated state, frequency $-z$ of $F$ with $z>K$ contributes the multiplier $2(z-K)$ for $Q$. Divide the fourth derivative transform by $z^4$. For the regular part use the supremum of $2(z-K)/z^4$. For the jumps use the pointwise Fourier bound $J/\sqrt{2\pi}$ and $\int_K^\infty(z-K)^2 z^{-8} dz=1/(105K^5)$. For the second norm use the third weak derivative and maximize $2(z-K)/z^6$. This gives

$$
 r=\frac{54 C_4}{256K^3}+J\sqrt{\frac{2}{105\pi K^5}},
 \qquad
 d=\frac{2\cdot 5^5 C_3^2}{6^6 K^5}.
$$

## 4. Why the probability error is much smaller than the state error

Let $\Delta=\Psi-\Phi$. Duhamel's formula using the **actual** propagator and forcing $Q\Phi$ gives $\|\Delta(t)\|\le tr$ for $0\le t\le T$. Set $\varepsilon=Tr$.

Now take any self-adjoint internal contraction $D$, compressed to the invariant subspace. Propagate $D\Phi(T)$ **backwards under the reference**. The resulting $\Phi_D(t)$ has exactly the form in section 2 with input $w=W_*^\dagger D W_*v$. Its Fourier bounds are therefore the same. In $i\partial_t\Delta=(P+B)\Delta+Q\Psi$, test against this backward solution. The absolute value of the resulting inner product satisfies

$$
 \begin{aligned}
 |\langle D\Phi(T),\Delta(T)\rangle|
 &\le \int_0^T \left(
 \|Q^{1/2}\Phi_D(t)\|\ \|Q^{1/2}\Phi(t)\|
 +\|Q\Phi_D(t)\|\ \|\Delta(t)\|\right)dt\\
 &\le Td+\varepsilon^2/2 .
 \end{aligned}
$$

The expectation difference for $D$ is at most twice this bound plus $\varepsilon^2$. For an effect $0\le M\le I$, use $D=2M-I$. The final internal trace distance, defined as half the trace norm of the difference of density matrices, is bounded by

$$
 \delta=Td+\varepsilon^2.
$$

It follows that the entire count distribution has total variation distance at most $\delta$ from the reference. For any count $X\in[0,N]$, including $m$ or the number of filled sinks, the mean error is at most $N\delta$ and the variance error at most $N^2\delta$. For the latter use $\mathrm{Var}(X)=\min_{0\le x\le N}\mathbb E[(X-x)^2]$ and compare the same bounded cost at every $x$.

## 5. How close is the clock to free evolution?

Under $|P|$ alone, the packet differs from pure translation in norm by at most $2c_4/K^4$, since only negative momenta acquire different phases. Set $\eta=\varepsilon+2c_4/K^4$. The joint state differs in vector norm by at most $\eta$ from the product of the freely evolved clock and $W_*v$, using the same purification. The reduced clock trace distance is at most $\eta$. The probability of $q<2NU$ at readout is at most $\varepsilon^2$, because the translated reference has no support there.

| Carrier $K$ | Clock trace distance below | Internal event error below | Count mean error below | Count variance error below |
|---:|---:|---:|---:|---:|
| 8 | 0.0047 | $2.2\times10^{-5}$ | 0.022 | 22 |
| 16 | 0.00067 | $4.5\times10^{-7}$ | 0.00045 | 0.45 |
| 32 | 0.000099 | $10^{-8}$ | $10^{-5}$ | 0.01 |
| 100 | 0.0000045 | $2.1\times10^{-11}$ | $2.1\times10^{-8}$ | $2.1\times10^{-5}$ |
| 500 | $6.6\times10^{-8}$ | $4.4\times10^{-15}$ | $4.4\times10^{-12}$ | $4.4\times10^{-9}$ |

Trace distance alone cannot control unbounded energy. Initially $\langle P\rangle=K$ and $\langle P^2\rangle=K^2+c_1^2$, so the mean of $|P|$ is in $[K,K+c_1^2/(2K)]$ and its standard deviation is at most $c_1$. The interaction annihilates both the initial state and $\Phi(T)$. Conservation of the mean and variance of $H$ gives

$$
 |\Delta\langle |P|\rangle|\le a\varepsilon^2,\qquad
 |\Delta\sigma_{|P|}|\le \sigma_{B,T}\le a\varepsilon,\qquad
 |\Delta\mathrm{Var}(|P|)|\le 2c_1a\varepsilon+(a\varepsilon)^2 .
$$

The middle estimate uses the triangle inequality for centered operator vectors, valid even when the operators do not commute. At $K=32$ the absolute changes in clock energy mean and variance are below $3.2\times10^{-10}$ and $7.7\times10^{-8}$ respectively.

All bounds are unconditional at $T=2004U$. They do not give the same accuracy after postselection, guarantee later separation, or imply exact clock recovery. The block rotations conserve free internal energy individually. The [earlier clock](../HDBLAST_UNITARY_20261215/autonomous.md) transferred amplitude into a band of energies with different free phases. Its variance result addresses a different physical assumption.

Run `python3 -I -B clock.py` to check the inequalities with rational arithmetic, using only $98<U<99$ and $3.14159<\pi<3.14160$. The printed decimals are for convenience.

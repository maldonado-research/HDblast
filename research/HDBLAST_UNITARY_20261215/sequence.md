# One clock passing many prepared sites

[Study guide](README.md) · [Single clock calculation](autonomous.md) · [Rational replay](sequence.py)

The [one-site construction](autonomous.md) leaves a changed clock. Can the same clock pass several sites without being reset? In three finite examples, **yes**. For 1,000 sites there is more than an 82.8% chance of finding at least one pair and the clock beyond the last site at readout. Every site starts with its own parent and excited store. The clock starts with mean energy near 500, comparable to all the bare parent energies together.

| Sites $n$ | Carrier momentum $K$ | State error below | Joint probability above | Clock variance gain above at balance |
|---:|---:|---:|---:|---:|
| 10 | 8 | 0.000221 | 1.75% | $10^{-7}$ |
| 100 | 32 | 0.000426 | 16.2% | $1.7\times10^{-6}$ |
| 1,000 | 500 | 0.000526 | 82.8% | $8.7\times10^{-6}$ |

These are bounds. The event counts **at least one** conversion among many attempts. For any single specified site the joint lower bound with the clock downstream is only 0.172%. The carrier, preparation cost and elapsed time vary between rows. The sites have separate internal degrees of freedom. No particles from different sites collide, stimulate emission or exchange energy directly.

## The system

Take $n$ distinguishable copies of the [two-level model](reservoir.md) with the same gap $\omega\in[0.0125,0.0155]$, strength 0.015 and cutoff 0.04. Each copy has its own pair continuum. Only one clock moves, initially in the [same packet](autonomous.md) of width $L=4U$ with carrier $K$. With $h$ supported on $[0,U]$, set

$$
 J=\sum_{j=0}^{n-1} H_{0,j},\qquad
 \mathcal H_n=|P_q|+J+\sum_{j=0}^{n-1}h(q-jU)V_j .
$$

The profiles have disjoint interiors. Their sum as an interaction operator has norm at most $v_*=0.001223$ since at most one is active at any $q$. We have $\|J\|\le n b$ with $b=0.0274$. Read out at $T=(n+4)U$. The region downstream of the last profile is $q\ge nU$.

For the generator with $P_q$ replacing $|P_q|$, the translating reference is

$$
 \Phi_n(t,q)=e^{iK(q-t)}\chi(q-t)\bigotimes_{j=0}^{n-1}\psi(q-jU).
$$

Differentiating verifies this expression. All factors are bare parents before the corresponding profile. At readout all are past it on the translated packet. Completed factors continue with free phases. At fixed $q$ the energy and pair-count measurements on completed factors are independent and their probabilities are independent of $q$. Thus their joint probabilities in the reference also factor after integrating over the packet. This property is used only for those observables in the reference. The actual sites may become correlated through the clock.

## Bounding the state error without enumerating the joint states

For $k$ completed sites, derivatives of their product apply powers of $-i$ times the sum of their free Hamiltonians. In a simultaneous energy measurement, the sum has absolute value at most $b$ times the number of conversions. This count has the reference law $\operatorname{Bin}(k,P_r)$ with $P_r$ the one-site reference probability. By [the one-site estimates](autonomous.md) and the [reference yield](reservoir.md),

$$
 p_0=0.00177<P_r<\alpha^2,\qquad \alpha=0.061 .
$$

For $N\sim\operatorname{Bin}(n,\alpha^2)$ the norm of the order $r$ spatial derivative of the completed product is therefore bounded by $M_r=b^r\sqrt{\mathbb E N^{2r}}$. This follows by adding trials and increasing the success probability to dominate the count. Unstarted factors are constant. One active factor has derivative bounds $b_1,b_2,b_3$ from [the clock calculation](autonomous.md). The product rule gives bounds for the derivatives of the internal product even where no profile is active,

$$
 d_1=M_1+b_1,\qquad d_2=M_2+2 M_1 b_1+b_2,\qquad
 d_3=M_3+3M_2 b_1+3 M_1 b_2+b_3.
$$

The spatial derivative bounds hold almost everywhere, with the same weak regularity at each interface as for one site. Put $c_j=\|\chi^{(j)}\|_2$ and $C=c_3+3c_2 d_1+3c_1 d_2+d_3$. The negative-frequency tail estimate and Duhamel comparison then give

$$
 \|\Psi_n(T)-\Phi_n(T)\|\le\varepsilon=\frac{8T C}{27K^2}.
$$

The reference joint event of a downstream clock and at least one conversion has probability $1-(1-P_r)^n$. Projecting and subtracting the norm error gives an actual lower bound

$$
 \left[\sqrt{1-(1-p_0)^n}-\varepsilon\right]_+^2 .
$$

For a specified site replace the expression inside the square root by $p_0$. Here $[z]_+=\max(z,0)$. Neither estimate assumes that actual conversions are independent.

## Energy, variance and limits

Denote actual mean clock energy loss by $W_c$ and one-site reference mean internal shift by $W_r$. Total energy is conserved. At readout the interaction annihilates the reference and $\|J\Phi_n\|\le M_1$, so

$$
 |W_c-nW_r|\le 2\varepsilon M_1+(nb+v_*)\varepsilon^2 .
$$

In each row this error is smaller than the smaller of the two [reference endpoint sign margins](reservoir.md) multiplied by $n$. The remaining margin exceeds $1.8\times10^{-7}n$. Continuity gives **at least one** common store gap within the bracket where the unconditioned mean clock energy is unchanged. It may depend on the row. We have no uniqueness result for multiple sites.

For a completed single site the reference second moment of its internal energy exceeds $0.0000174 P_r$. Independence of the reference energy outcomes gives $\langle J^2\rangle_{\Phi_n}>0.0000174 n p_0$, since the cross contribution is $n(n-1)W_r^2$. At readout, the reference norm of $(|P_q|-K)^2\Phi_n$ is at most $c_2+2c_1 M_1+M_2$. At any balancing gap, use the [one-sided variance estimate](autonomous.md) with these values to obtain

$$
 \Delta\operatorname{Var}(|P_q|)>
 0.0000174 n p_0
 -2K\frac{2\cdot5^5 C^2}{6^6 K^5}
 -2\varepsilon(c_2+2c_1 M_1+M_2).
$$

[Exact checks](sequence.py) use rational bounds, outward integer square roots and factorial moments for binomial powers through degree six. The table does not optimize clock energy. These finite examples leave open scaling at fixed resources, large-time separation and the dynamics of an actual many-particle sector.

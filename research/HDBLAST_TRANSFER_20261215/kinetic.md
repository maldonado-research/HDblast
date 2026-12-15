# Who supplies the energy when the grid loses phase coherence?

[Guide](README.md) · [Massive grid](grid.md) · [Dephasing](dephasing.md) · [Reproduce the calculation](kinetic.py)

**A pulse can leave more daughter pairs while the dephasing channel removes energy.** A different duration can leave more pairs because more donor energy was released, even as the noise supplied less energy. A still longer duration can make the noise the main source of the extra daughter energy. These distinctions persist at small, nonzero coupling in the finite system below.

## Readout after switching off

Use model B of [the one-dimensional grid](grid.md). The two donors start at labels $+3,-3$ in a box of side 8. Daughters have mass 1. The donor mass permits a resonant split, and the same interaction connects other splits with both signs of the energy mismatch. The two unit-strength Hermitian matrices are cubic conversion $C$ and reversible scattering $S$. Set $V=C+\lambda S$, with $\lambda=0$ or $1$.

Multiply the entire interaction by $\gamma g(t)$, where $g(t)=\sin^2(\pi t/T)$ on the pulse. Dephase distinct **many-body occupation states** at a common physical rate $\nu$. This resolves different momenta even at equal energy. Let $\tau=\gamma^2\int_0^Tg^2dt=3\gamma^2T/8$. The following table uses $\nu=1$ and the limit $\gamma\to0$ at fixed $\tau$. Every entry is a total for two donors. Each pair consists of a boson and a fermion. The redirected column counts the subset of fermions that have changed species.

| $\tau$ | Scattering | Pairs | Redirected | Donor energy lost | Daughter energy | Energy from noise |
|---:|:---|---:|---:|---:|---:|---:|
| 20 | off | 1.499869 | 0 | 5.338964 | 5.629487 | +0.290523 |
| 20 | on | 1.551847 | 0.203614 | 5.575315 | 5.342564 | −0.232751 |
| 150 | off | 1.500000 | 0 | 5.339429 | 5.630866 | +0.291437 |
| 150 | on | 1.576230 | 0.261905 | 5.585101 | 5.738384 | +0.153283 |
| 300 | off | 1.500000 | 0 | 5.339429 | 5.630866 | +0.291437 |
| 300 | on | 1.575741 | 0.225193 | 5.483293 | 6.306130 | +0.822836 |

At $\tau=20$ scattering releases an extra 0.236352 from donors. The change in the noise contribution is −0.523275, leaving 0.286923 less in daughters. At $\tau=150$ the extra 0.245671 released by donors more than covers a drop of 0.138154 from noise. At $\tau=300$ the noise supplies 0.531399 of the extra 0.675264. Energies include rest energy. The numbers refer to different durations of one protocol, each read out after the pulse. They are not measurements of the Universe.

## A controlled reduction of the full density matrix

Let $D$ be the free energy matrix minus the initial energy times the identity. Let $P$ retain the diagonal of a matrix in the occupation basis and $Q=I-P$. Start in the two-donor basis state. In physical time the density matrix obeys

$$
 \dot\rho=(\mathcal A+\gamma g\mathcal B)\rho,\qquad
 \mathcal A=-i[D,\cdot]-\nu Q,\qquad \mathcal B=-i[V,\cdot].
$$

The noise is equivalent to projective measurements of the complete occupation state at Poisson rate $\nu$, with outcomes discarded. Use Hilbert–Schmidt norms for matrices, Euclidean norms for diagonal vectors and $b=2\|V\|_{\rm op}$, so $\|\mathcal B\|\le b$. Write $p=P\rho$, $q=Q\rho$. Positivity and trace preservation imply $\|\rho\|\le1$. The homogeneous propagator on $Q$ contracts at rate $\nu$ because both compressed commutators are skew-adjoint. Since $P\mathcal BP=0$ and $q(0)=0$,

$$
 \|q\|\le\gamma b/\nu,\qquad \|\dot p\|\le\gamma^2 b^2/\nu .
$$

There is an additional cancellation on this graph. Put $J=(-1)^{N_b+N_d/2}$. The number $N_d$ of redirected fermions is zero or two. Both types of edge flip the parity, so $JVJ=-V$, while $J$ commutes with $D$. Split $q=q_o+q_e$ into the odd and even parts under conjugation by $J$. Only $q_o$ drives $p$. The even coherence is forced by $\gamma gQ\mathcal B q_o$, giving $\|q_e\|\le\gamma^2b^2/\nu^2$.

Define $K=-(\mathcal A|_Q)^{-1}\mathcal BP$. This map lands in the odd subspace and has norm at most $b/\nu$. For $R=q_o-\gamma gKp$ the exact equation is
$$
 \dot R=\mathcal A R+\gamma g\mathcal Bq_e
             -\gamma \dot g Kp-\gamma g K\dot p .
$$
At the start $R=0$. Using $|\dot g|\le\pi/T$ and integrating the damped forcing bounds $\|R\|$ by $2\gamma^3 b^3/\nu^3+\pi\gamma b/(T\nu^2)$.

Substitution into $\dot p$ gives the leading generator $L=P\mathcal BK$. Its entries for $i\ne j$ are
$$
 L_{ij}=\frac{2\nu|V_{ij}|^2}{\nu^2+(D_i-D_j)^2},\qquad
 L_{jj}=-\sum_{i\ne j} L_{ij}.
$$
The matrix is symmetric with zero column sums. Its exponential contracts Euclidean norm by the graph Laplacian identity. For $\tau(t)=\gamma^2\int_0^t g^2 ds$, variation of constants therefore gives the **uniform error on the pulse**
$$
 \sup_{0\le t\le T}\|p(t)-\exp(\tau(t)L)p(0)\|_2
 \le \gamma^2\left(\frac{16\tau b^4}{3\nu^3}
                         +\frac{\pi b^2}{\nu^2}\right).
$$
This is a fixed-grid, fixed-$\nu>0$ estimate. It is not uniform as $\nu\to0$ or $\tau\to\infty$. A dephaser resolving only pair number need not damp the full $Q$ space, so the proof would fail there.

## Energy balance

Write $H=D+\gamma gV$. The explicit switching and dephasing terms in $d\langle H\rangle/dt$ integrate to

$$
 W_{\rm sw}=\gamma\int_0^T\dot g\,{\rm tr}(Vq)\,dt,\qquad
 W_{\rm noise}=-\nu\gamma\int_0^Tg\,{\rm tr}(Vq)\,dt .
$$

The Hamiltonian commutator contributes zero. Because $g$ vanishes at the endpoints, $W_{\rm sw}+W_{\rm noise}=D^\top p(T)$, with $D$ on the right read as its vector of entries. Thus
$E_{\rm daughters}=E_{\rm donor\ loss}+W_{\rm sw}+W_{\rm noise}$.
The switching term is bounded by $2\gamma^2 b\|V\|_{\rm HS}/\nu$ since the pulse has total variation two. The nonselective projection preserves the mean bare energy at each event but can change the mean interaction energy. Its integrated contribution survives in the limit. This accounting assigns no temperature or microscopic cost to the noise source.

For B, $\|V\|_{\rm op}<5$ and $\|V\|_{\rm HS}<95$ from the 331-state row bound. For **$0<\gamma\le10^{-6}$**, the table's three finite $\tau$ values and $\nu=1$, the population error in 1-norm is below 0.000305 after multiplying by $\sqrt{331}<19$. Count errors are below 0.00061 per run. Donor loss, daughter energy and noise errors are each below 0.0061, using diagonal magnitudes below 20 and including switching in the noise error. The signs of the count, donor-loss, daughter-energy and noise differences in the table survive this allowance, as do the individual noise signs. This is a sufficient bound for very long pulses, with $T=8\tau/(3\gamma^2)$.

## Why the earliest changes disagree

In the limiting chain let $L_c,L_s$ be the generators on the two disjoint edge sets and $v$ the initial probability vector. The change means scattering on minus off. Since $L_s v=L_sL_c v=0$, the first possible population change is $\tau^3 L_sL_c^2v/6$. Write $N$ and $E$ for pair count and daughter energy as vectors. Since $N^\top L_s=0$,

$$
 \Delta E=\frac{\tau^3}{6}E^\top L_sL_c^2v+O(\tau^4),\qquad
 \Delta N=\frac{\tau^4}{24}N^\top L_cL_sL_c^2v+O(\tau^5).
$$

Both leading signs follow for **every fixed $\nu>0$**. Immediately after two cubic jumps, the two original fermion labels satisfy $2\le p\le4$ and $-4\le r\le-2$. Every redirect has $u\in\{-1,0,1\}$ and $v'=p+r-u$. Both new labels lie strictly inside $(r,p)$. By strict convexity of the massive dispersion, the sum of the two energies decreases at fixed total momentum. The bosons are unchanged. Thus the energy coefficient is negative. The same leading change holds for the noise because scattering leaves donor energy fixed.

On those original two-pair states $N^\top L_c$ is strictly negative because at least the inverse production edges are open. On redirected states it vanishes. Scattering moves positive weight from the former to the latter, giving a strictly positive quartic count coefficient. For $\nu=1$ the two coefficients are approximately −0.0810984 and +0.0131386. This expansion orders powers of the slow variable $\tau$ **after** the weak-coupling limit.

## Reproduction and long-time limitation

Run **python3 -I -B kinetic.py** with NumPy and SciPy. The sparse exponential uses [the numerical grid](grid.py) and integrates $D^\top L_c p$ and $\lambda D^\top L_s p$ separately in $\tau$ as an energy check. It agrees with the independent computation below to within $10^{-10}$.

The integer calculation uses the independently enumerated B states in [the grid certificate](grid_exact.py). With $S_0=2^{80}$ the edge amplitudes and diagonal energies have errors at most $1/S_0$ and $160/S_0$. For $\nu=1$, amplitudes bounded by one and the derivative of $1/(1+x^2)$ bounded by one, the rate error including flooring is below $1000/S_0$. Including diagonal closure and at most 32 neighbors bounds the induced 1-norm generator error by $64000/S_0$. Stochastic contraction limits the accumulated error to $\tau$ times this amount.

For the rounded generator $\widehat L$ the code verifies that $P_*=I+\widehat L/4$ is stochastic. Each length-10 step of its semigroup averages $P_*^j$ with Poisson weights of mean 40. Conditioning on $j\le160$ costs at most twice the discarded probability, bounded before doubling by $40^{161}/[161!(1-40/162)]$. Each application of $P_*$ floors every component once on the $1/S_0$ grid. The weighted sum is floored once more. Thus the added 1-norm error per step is at most $331\cdot161/S_0$. Over 30 steps the total probability error is below $10^{-15}$, and the tabulated limiting observables have error below $10^{-13}$ before display rounding.

Finally, symmetric rates give a uniform stationary distribution on the connected component of the initial state. Taking $\tau\to\infty$ **in the limiting chain** gives 16 accessible states without scattering and 331 with it. The mean counts approach 1.5 and 1.637462 respectively. With scattering, mean daughter energy approaches 8.492206, greater than the 7.119239 initially present, because the noise contributes about 2.879536. This is an artifact of a unital noise model that supplies energy without a finite bath budget. A physical reservoir would require justified transition rates and explicit accounting for its own energy.

## Taking the long-pulse limit directly

The noise artifact persists for the full evolution as $T\to\infty$ with fixed $\nu>0$, bounded $\gamma>0$ and $\gamma^2 T\to\infty$. This includes fixed nonzero coupling. The earlier error bound grows with $\tau$, so use just the beginning of the pulse.

For fixed $A>0$, take $t_A$ such that $\tau(t_A)=A$. Then $t_A/T\to0$ because $\int_0^{t_A/T}\sin^4(\pi s)ds=A/(\gamma^2T)$. In particular $g_A=g(t_A)\to0$. On this increasing part of the pulse all the preceding coherence bounds can be refined by retaining the factors of $g$. Indeed $g(s)\le g(t)$ for $0\le s\le t\le t_A$, so the damped integrals give
$$
 \|q(t)\|\le\gamma b g(t)/\nu,\qquad
 \|q_e(t)\|\le \gamma^2 b^2 g(t)^2/\nu^2,\qquad
 \|R(t)\|\le 2\gamma^3 b^3 g(t)^3/\nu^3+\pi\gamma b/(T\nu^2).
$$
Integrate $\gamma b g(t)\|R(t)\|$ and use $\int_0^{t_A} g^4 dt\le g_A^2 A/\gamma^2$ to obtain
$$
 \|p(t_A)-e^{AL}p(0)\|_2\le
 2\gamma^2 b^4 g_A^2 A/\nu^3+\pi\gamma^2 b^2 g_A t_A/(T\nu^2)\to0 .
$$

On the initial connected component of dimension $d$, the normalized identity $I/d$ is stationary throughout. The exact propagator contracts Hilbert–Schmidt distance to it. For each $0<s\le1$ the limiting upper bound on this distance at $sT$ is thus $\|e^{AL}p(0)-I/d\|$ in diagonal notation. Send $A\to\infty$ using the connectivity of the rate graph. This proves convergence to the same uniform state through switch-off. Finally,
$$
 W_{\rm sw}=\gamma\int_0^1\pi\sin(2\pi s)\operatorname{tr}(V q(sT))\,ds\longrightarrow0
$$
by dominated convergence. Thus the limiting energy surplus above the input comes from the prescribed noise in this finite model. This argument gives no volume-independent relaxation time.

## Related work

[Lesanovsky and Garrahan](https://arxiv.org/abs/1307.8078) derive a classical master equation for a strongly dephased Rydberg gas. [Levi, Gutierrez and Lesanovsky](https://arxiv.org/abs/1602.01314) examine how changing the dephasing strength affects that quantum system. These are precedents for the reduction of coherent evolution to stochastic dynamics. The graph, time-dependent pulse and energy comparisons here are specific to the two-donor model.

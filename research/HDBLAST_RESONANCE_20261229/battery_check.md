# An occupation-basis check of the energy register

[Register calculation](battery.md) · [Direct test](battery_check.py) · [Vacuum triplets](triplets.md)

**An odd count and a phase effect require different resources.** With a squeezed homogeneous oscillator and all higher oscillators in vacuum, a register reaching six energy units can already supply an odd event. To distinguish the two squeeze signs at order $\lambda^2$ the register must reach at least eight units and retain coherence across a gap of two.

## Check in fourteen oscillators

Run `python3 -IB battery_check.py` with NumPy beside [fock.py](fock.py) and [vacuum_check.py](vacuum_check.py). This test uses a synthetic state, a level cutoff $M=3$, pulse length $L=0.37$ and $z=-0.29+0.23i$. The pure register amplitudes are proportional to $(m+1)\exp[i(0.19m+0.013m^2)]$ for $0\le m\le B$. The entries below are the coefficients of $\lambda^2$ in the probability of odd homogeneous count. The last column replaces the register by its mixture in the energy basis and applies to either squeeze sign.

| Maximum register energy $B$ | Original | Flipped | Diagonal mixture |
|---:|---:|---:|---:|
| 6 | 5.31546947e−7 | 5.31546947e−7 | 5.31546947e−7 |
| 8 | 2.34655261e−6 | 5.63322436e−6 | 3.98988849e−6 |
| 12 | 4.97468788e−6 | 1.63978587e−5 | 1.06862733e−5 |

The program integrates the Cartesian harmonics as [sphere monomials](fock.md) and enumerates all 2025 nonzero signed monomials of the normally ordered quartic. Terms with $p_i$ creators and $q_i$ annihilators of mode $i$ have multiplicity $4!/\prod_i(p_i!q_i!)$. Their field energy change is $\Delta=\sum_i n_i(p_i-q_i)$. Multiply each angular tensor by its multiplicity and $I(\Delta)/(12U)$ with $U=16\pi^2$. Direct 36-node Gauss–Legendre quadrature integrates the [pulse](switching.md) times $e^{i\Delta\eta}$ on $[-L,0]$.

Each term acts by four ordinary number-state ladder operations and sends register level $m$ to $m-\Delta$ if in range. The incoming homogeneous amplitudes obey

$$
 u_0=(1-|z|^2)^{1/4},\qquad
 u_{2r}=\bar z\sqrt{(2r-1)/(2r)}\,u_{2r-2}.
$$

The code retains even input counts through 50 and leaves output counts unrestricted. With $q=|z|^2=0.137$, the discarded contribution to $\langle N_1+1\rangle$ is bounded by $\sum_{r\ge26}(2r+1)q^r<3\times10^{-21}$.

The program projects the resulting joint vectors on odd homogeneous count and sums amplitudes **at equal final occupations and equal final register level** before squaring. It checks the result for every basis input of the register as well as the complex superposition.

## The two paths

For $M=3$ the allowed higher-level triples are the three permutations of $(2,2,3)$ and one $(3,3,3)$. Write $D_4=3$, $D_5=1$ and $J_j=I(2j)$. The two ways to arrive at homogeneous count $2r+1$ have factors $\sqrt{2r+1}u_{2r}$ and $\sqrt{2r+2}u_{2r+2}=\bar z\sqrt{2r+1}u_{2r}$. Their register costs are $2j$ and $2j-2$. Summing $(2r+1)|u_{2r}|^2$ gives $1/(1-q)$. With the [angular normalization](triplets.md) this yields

$$
 D(z,c)=\frac{2}{3U^2(1-q)}\sum_{j=4}^5 D_j
 \sum_{p=0}^B\left|J_jc_{p+2j}+\bar z J_{j-1}c_{p+2j-2}\right|^2 ,
$$

where amplitudes beyond the cap vanish. For this comparison the program uses the analytic Fourier transform. The direct Fock result agrees within relative tolerance $4\times10^{-13}$ plus absolute tolerance $10^{-21}$.

The finite input cutoff leaves only the creation path at output count 51 and omits higher outputs. Since $|u_{2r}|^2\le q^r$, $|J_j|\le L$ and a register shift has norm at most one, the resulting absolute error in $D$ is bounded by

$$
 \frac{8 L^2}{3U^2}\left[51 q^{25}(2\sqrt q+q)+(1+\sqrt q)^2\,3\times10^{-21}\right]<3\times10^{-25}.
$$

The check finds register matrix elements only on the diagonal and at separation two. Dephasing removes exactly the cross term, giving the average of the two signs. A common free time shift sends $z\mapsto z e^{2it}$ and $c_m\mapsto c_m e^{-imt}$, leaving the probability invariant. A test at $t=0.72$ checks the relative phase convention. For these inputs the largest populated register level $m\ge6$ always has an unmatched annihilation path with $j=4$ and $p=m-6$. Complete cancellation is impossible.

## Reversibility and domain

Let $S_\Delta$ shift the register down by $\Delta$ with zero extension. Then $S_\Delta^\dagger=S_{-\Delta}$, and $S_\Delta^\dagger S_\Delta$ projects onto the inputs for which the shift fits. The shifts themselves lose boundary states. The full generator is Hermitian since each field monomial has its adjoint with opposite frequency and $I(-\Delta)=\overline{I(\Delta)}$. Every transition conserves the sum of free field and register energies. At fixed total energy the space is finite, so exponentiation gives a unitary in each sector with inverse obtained by reversing $\lambda$.

At $B=8$ the code builds the complete joint sectors of total energies 6 and 8, with 1105 states together. It checks every transition and its reverse conjugate. A 19th-order exponential series applied at $\lambda=1$ and then $-1$ recovers a normalized complex test vector within $2\times10^{-15}$ per component and preserves both sector norms. This is a numerical check of the chosen generator. It does not model the physical preparation of the register or guarantee that the quadratic coefficient approximates a probability at unit coupling.

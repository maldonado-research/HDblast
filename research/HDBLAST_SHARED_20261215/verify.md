# Checking the collision law in fermionic Fock space

[Study guide](README.md) · [Independent calculation](verify.py)

**After five encounters the full quantum calculation agrees with the population law to less than $6\times10^{-15}$ in the tested entries.** The check retains all five donors and all five outgoing modes, including their phases. One stress test transfers a pair back into an empty donor with probability one. The five-step test checks the reduction used for longer runs.

## Two unitary operations

Take one shared boson $b$, one shared fermion $\ell$, and fresh donor and outgoing fermions $a_j,d_j$ at each step. Only donors can be occupied initially. All energies are in the same units. We use the resonant free Hamiltonian
$$
 H_0=\tfrac12\sum_j n_{a_j}+\tfrac14\left(n_b+n_\ell+\sum_j n_{d_j}\right).
$$
In the interaction picture put $C_j=a_j\ell^\dagger b^\dagger$ and $R_j=d_j^\dagger\ell$. Apply the collision and then the outgoing rotation,
$$
 U_j=e^{-i\theta(C_j+C_j^\dagger)},\qquad
 S_j=e^{\phi(R_j-R_j^\dagger)},\qquad
 \phi=\arcsin\sqrt{s}.
$$
The order in $C_j$ fixes its fermionic sign. In mode order $(\ell,a_1,\ldots,a_N,d_1,\ldots,d_N)$ each fermionic annihilator has $\mathrm{diag}(1,-1)$ on all earlier modes, $|0\rangle\langle1|$ on its own mode and identities on all later modes. This Jordan–Wigner representation includes signs from occupied spectator modes. The script checks the canonical anticommutation relations before any restriction of the space.

Both operations preserve total fermion number $F$, the difference $I=n_b-n_\ell-\sum_j n_{d_j}$ and $H_0$. In fact $H_0=F/2+I/4$. The initial sector has $I=0$ and $F\le N$, so $n_b\le N$. With $N=5$ the script constructs operators on $6\cdot2^{11}=12{,}288$ basis states, checks all nonzero matrix elements against the three conserved quantities and then evolves the 1,024 states in the union of allowed sectors. The boson cutoff removes no reachable transition.

## Why the reduced density is diagonal

Fix one initial donor bit string. Its total $F$ is sharp. Once the final donor and outgoing bits are specified, $F$ fixes $n_\ell$ and $I$ fixes $n_b$. Two different occupations of the shared modes therefore have orthogonal spectator states. This argument applies after each unitary, and the conclusion extends to mixtures of initial bit strings. The global state can still have substantial coherence.

Write $p_{m,l}$ for the joint probability of $n_b=m,n_\ell=l$ just before the collision. Each two-state block exchanges an occupied donor at $(m,0)$ with an empty donor at $(m+1,1)$. The matrix element has magnitude $\sqrt{m+1}$. For a fresh independent donor of occupation probability $f$ the signed probability flow is
$$
 D_m=f p_{m,0}-(1-f)p_{m+1,1},\qquad
 J_m=D_m\sin^2(\theta\sqrt{m+1}).
$$
Subtract $J_m$ from $p_{m,0}$ and add it to $p_{m+1,1}$. Next move a fraction $s$ of the updated $p_{m,1}$ to $p_{m,0}$ at every $m$. The same rule holds for a fixed bit string with $f$ replaced by the current bit. Averaging the single-bit rule with constant $f$ requires independent donors. Correlations with previously used donors or returning outgoing modes would require separate treatment.

Two coherence checks probe the unitary operations directly. With the above conventions, the two-state rotations give
$$
 \langle C_j\rangle_{\rm after\ collision}
   =\tfrac i2\sum_m D_m\sqrt{m+1}\sin(2\theta\sqrt{m+1}),\qquad
 \langle R_j\rangle_{\rm after\ rotation}
   =\sqrt{s(1-s)}\,\Pr(n_\ell=1\ \text{before rotation}).
$$
The script measures these expectations in the untraced states for every initial bit string.

## Reproduce the checks

Run with NumPy and SciPy.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The sparse matrix exponentials act on 32 initial columns. After every collision and outgoing rotation the script compares the complete $12\times12$ shared density matrix to the diagonal law, both for each column and for independently weighted Bernoulli mixtures. It also checks the column Gram matrix, energy expectations and the two coherences. The reduced matrices are readouts only. No state is reset between steps.

| Angle | Outgoing probability $s$ | Donor mixtures $f$ | Largest single-step reverse probability over bit strings |
|---|---|---|---:|
| $\pi/64$ | 0, 0.001, 0.01, 0.1, 1 | 1, 0.5 | 0.0000231 |
| $\pi/3$ | 0.37 | 0.37, 0.5 | 0.5533400 |
| 1.37 | 0.63 | 0.08, 0.91 | 0.3411482 |
| $\pi/2$ | 0 | 0.5 | 1 |

At $\theta=\pi/3$ and $s=0.37$, the largest measured magnitudes of the two coherences are about 0.433 and 0.471. At $\theta=\pi/2$ and $s=0$ a donor sequence beginning with 1 then 0 creates a pair and completely reverses the process. All eight settings passed the $10^{-12}$ numerical tolerance at all 80 readouts. The test is specific to this sequence of resonant interactions and initially empty outgoing modes. It cannot establish that the same interactions or fresh modes occur in a cosmological plasma.

# A direct check in the fourteen oscillators

[Python](cartesian_blocks.py) · [Projected overlaps](cartesian_blocks.csv)

The calculation keeps every Cartesian number state with fixed even $N,E$ and the four reflection parities of the initial singlets. Reflecting axis $i$ flips $b_i$ and each off-diagonal tensor oscillator $c_{ij}$ incident on $i$. All other modes keep their signs. Each monomial in the interaction preserves these parities. This leaves 25 blocks for $N=0,2,4,6,8$, including 4,930 states at $(N,E)=(8,22)$. No identities for rotation-invariant polynomials enter this test.

Use the six symmetric off-diagonal tensors with entries $1/\sqrt2$ and the three traceless diagonal rows of a Hadamard matrix divided by two. Apply the annihilation and creation square roots to each number ket. The reverse matrix is the transpose of the forward one. For an initial radial pair state at a level with $m$ modes and $2k$ particles, the squared component at occupations $(2j_1,\dots,2j_m)$ is

$$
 \frac{\prod_i {2j_i\choose j_i}}{4^k (m/2)_k / k!},
 \qquad \sum_i j_i=k .
$$

Here $(z)_k$ is the rising factorial. Expanding the $k$th power of the sum of squared creators gives the positive square roots as amplitudes. Each column starts with the normalized product of three such states at fixed $t_1$.

Write the evolved even amplitudes as $x_e$ and the odd amplitudes as $-i x_o$. Then $\dot x_o=V_{oe} x_e$ and $\dot x_e=-V_{eo}x_o$, with area as the independent variable. This is a real skew-symmetric generator $K$. Each Taylor step of degree 24 uses $|h|\max_i\sum_j|K_{ij}|\le 2$, bounding the spectral norm of $hK$ by 2. The unitary integral remainder is at most $2^{25}/25!$ per step in exact arithmetic. Floating-point roundoff is separate.

Each CSV value is the real matrix element $\langle L|U^\dagger\Pi_{t_1} U|R\rangle$, indexed by initial counts **left**, **right** and the final count **t1**. Off-diagonal entries multiply twice the real initial coherence. For example, at $(N,E)=(8,16)$ and area 0.15, initial states $(|0\rangle\pm|2\rangle)/\sqrt2$ in this radial notation give probabilities $0.449918$ and $0.020194$ for final $t_1=1$. Summing the columns as classical probabilities would miss the difference.

Run `python3 -IB cartesian_blocks.py` and `python3 -IB cartesian_blocks.py --rotated`. Both check stationarity of the protected direction in [the phase calculation](dark.md), normalization, the $E=N+4$ closed solution for $N\ge4$, and all 268 stored overlaps at areas 0.15 and 0.30. The second run rotates two diagonal tensors by a real orthogonal matrix. Its largest change here was below $3\times10^{-16}$. Use `--write` without `--rotated` to regenerate the table.

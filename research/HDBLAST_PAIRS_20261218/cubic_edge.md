# Where the environment channel closes

The [two-slab comparison](sharp.md) reduces the threshold test for every gap to one isolated slab. The table gives strict brackets for the hopping $J_*(E)$ at which the bottom of that residual channel reaches energy $E$. Units are the environment hopping energy. The cubic column gives hopping **per bond**.

| Energy | Half-line lower | Half-line upper | Cubic lower | Cubic upper |
|---:|---:|---:|---:|---:|
| 4.98 | .0387784784446 | .0387784784447 | .0128382840025 | .0128382840026 |
| 4.999 | .0584425817208 | .0584425817209 | .0192826409255 | .0192826409256 |
| 5 | .0594981878656 | .0594981878657 | .0196273628048 | .0196273628049 |
| 5.001 | .0605559026689 | .0605559026690 | .0199726494008 | .0199726494009 |
| 5.02 | .0810616960797 | .0810616960798 | .0266424113667 | .0266424113668 |

At the packet ceiling $5.001$ the matched-width cubic hopping, expressed on the half-line scale, is between $.0599179482024$ and $.0599179482027$. This is below the half-line threshold even though the band widths agree after multiplying cubic hopping by three. The spectral weight near the contact point affects the binding. The estimates with simpler [local comparisons](cubic.md) also apply and give explicit tail rates at selected hoppings.

Below the crossing, positive hopping allows an outgoing environment wave accompanied by a separating spectator. Above it the full environment tail is exponentially bounded. At equality the group velocity at the lower band edge vanishes. These statements concern energy and propagation. They do not establish a positive transition probability from the prepared incoming packet into an open environment channel.

## Reduction to an isolated slab

For either geometry use $T=-\partial_x^2/20$, $L=9.7$, $\delta=1/8$ and $b=6-E$. Put $b_J=0\oplus(K_J-\delta)$ where $K_J$ is the free daughter kinetic operator. The contact vector $e$ is at the first site of the half-line or at the origin of the simple cubic lattice. Write $X=|D\rangle\langle e|+|e\rangle\langle D|$. Let

$$
 \beta(J)=\inf\sigma(T+b_J-\mathbf1_{[0,L]} X).
$$

The edge with one environment wave and a separating spectator is $49/8+\beta(J)-\delta=6+\beta(J)$. We test the sign of $\beta(J)+b$. The essential spectrum of the isolated operator starts at $-\delta$. The spatially supported, internally finite-rank perturbation composed with the free resolvent is compact by local spatial compactness of the finitely many projected components. Thus a zero of the shifted bottom is a discrete eigenvalue. It must have a nonzero pair component because $T+b$ on the donor alone is strictly positive.

The kinetic operators increase continuously in operator norm with $J$. Their slopes on daughter states are positive with trivial kernel by the sine or Fourier transform. Testing a zero eigenvector at a smaller hopping gives strict negativity. Hence a zero is unique, and the signs at the ends of each bracket prove its existence. The two outer rows also enclose the whole range of critical hoppings for energies between them by monotonicity in $E$. They are above the lower hopping cutoffs of the [two-slab comparison](sharp.md).

## Nine cubic daughter modes

On the cubic lattice $K_J=J(6I-A)$ with $A$ the nearest-neighbor adjacency operator. The contact moments $\mu_r=\langle e,A^r e\rangle$ count walks returning to the origin. Odd moments vanish. For even length each direction must be paired with its inverse, giving

$$
 \mu_{2n}=\binom{2n}{n}\sum_{i+j+k=n}
 \binom{n}{i,j,k}^2 .
$$

Define monic polynomials $p_0=1$, $p_1(t)=t$, $d_i=\|p_i(A)e\|^2$ and $p_{i+1}(t)=t p_i(t)-(d_i/d_{i-1})p_{i-1}(t)$. Reflection symmetry eliminates the diagonal term. The script checks orthogonality and all retained norms by rational moments. Retain the orthonormal vectors $p_i(A)e/\sqrt{d_i}$ for $0\le i<9$. The adjacency has only nearest-neighbor coefficients $\sqrt{d_i/d_{i-1}}$ between these modes. Only the last mode can couple to their orthogonal complement because $A$ raises polynomial degree by at most one.

For an upper form, set the omitted space to zero. For a lower form decouple the final mode from the omitted space. Since $\|A\|\le6$, the cross term is bounded below by $-6J$ times the sum of the squared last-mode and omitted norms. The omitted block after this penalty is still bounded below by $b-\delta-6J>0$ in the checked range $J\le.04$. Subtract $6J$ from the last retained diagonal. Each retained adjacency coefficient is rounded down to a multiple of $2^{-100}$ by integer square root. The error norm is at most $2\cdot2^{-100}$ by row sums, so signed diagonal corrections of $2J\cdot2^{-100}$ on the whole retained daughter subspace preserve the desired form orders.

On the half-line the nine retained vectors are the actual sites. The omitted bond has strength $J$ and each side pays $J$ for its removal in the lower comparison. The omitted kinetic form after paying is still a sum of squared differences. The [half-line implementation](residual.py) uses these exact tridiagonal entries.

## Checking the signs

Both comparisons use the [directed elimination routines](checks.py). Multiply the spatial form by 20 and retain one additional length $L$ of free space on either side of the slab. Free exterior matrices are positive, even with the terminal penalty, since the full free potential is at least $b-\delta$ before the penalty. For the upper comparison use zero outer traces and extend by zero. For the lower comparison cut the exterior freely and discard its positive remainder.

Here is how the spatial and arithmetic errors are bounded. For a constant matrix potential $W$ let $B_0$ bound its norm by absolute row sums. For a step $s=L/2^{37}$ the linear interpolant between vectors $u,v$ has diagonal blocks $I/s+sW/3$ and off-diagonal block $-I/s+sW/6$. Add or subtract $B_0^2s^3 I$ at both endpoints. The upper form follows by testing the interpolant. For the lower form subtract that interpolant $l$, leaving a zero-trace remainder $r$. The kinetic cross term vanishes. Since $B_0s^2<1$ and $\|r\|\le s\|r'\|/\pi$, its own form is strictly above $\|r'\|^2/2$ for nonzero $r$. The other cross term has magnitude at most

$$
 \tfrac12\|r'\|^2 + 2B_0^2s^2\|l\|^2
 \le \tfrac12\|r'\|^2+B_0^2s^3(\|u\|^2+\|v\|^2).
$$

Join equal intervals by eliminating their midpoint. With diagonal block $x$ and cross block $y$ the midpoint block is $2x$ coupled through $y$ to the sum of the outer traces. If $z$ is the resulting quadratic correction on that sum, the new diagonal is $x+z$ and the cross block $z$. Record the signs of all eliminated pivots and double the count of previous interior negative directions. After 37 doublings add the two exterior penalties to the central slab faces.

Entries use integer units of $2^{-146}$. Initial rounding and each scalar Schur elimination introduce errors of at most one unit per entry. Adding or subtracting the remaining matrix dimension in those units on the diagonal bounds the symmetric error in form order. Each pivot is isolated by congruence before this rounding. A zero pivot aborts the check. Further congruences and trace substitutions preserve the order. At the left endpoint the upper form has a negative direction. At the right the lower form has only positive pivots. The essential-spectrum gap rules out a zero infimum without an eigenvector.

Run the following with Python's standard library. The optional flag on the last command repeats the cubic bisection before testing the two signs. All sign decisions use exact arithmetic.

~~~sh
python3 -I -B sharp.py
python3 -I -B residual.py
python3 -I -B cubic_edge.py
python3 -I -B cubic_edge.py --search
~~~

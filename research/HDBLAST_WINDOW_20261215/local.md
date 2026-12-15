# A check using only six derivatives

[Study](README.md) · [Enumeration](words.py) · [All-order argument](window.md)

A local estimate avoids any infinite series. It gives a much shorter common interval, $0<|t|\le7.33\times10^{-6}$, for the two flat examples. It is useful for checking how an unbounded boson enters the problem.

Use the same fields and constants $B_i,J_i$ as in [the main proof](window.md). The fermion fields have norm at most $\sqrt{B_i}$. In a unit input vector with vacuum bosons evolved to time $u$, the norm after applying any product of $d$ boson annihilation fields is bounded by

$$
 (J_b\sqrt{B_aB_c}\,|u|)^d.
$$

Indeed, differentiate the Heisenberg evolution of the whole product on the initial state. The initial result vanishes for $d>0$. Each commutator replaces one annihilator by a spatial integral of a fermion bilinear against one kernel of integral norm at most $J_b$. That bounded even operator commutes with the remaining bosons. The product rule gives $d$ terms and integration of the bound at degree $d-1$ gives the stated power. Work on finite-particle vectors and use the conserved charges for each sector reached by the fields. No finite ladder cutoff is used.

Start with $N_b$. The first commutator gives two cubic words. Each further commutator replaces a chosen field with the other two species and attaches one kernel. The two possible cubic vertices have opposite orientations, so only one acts on each chosen field. The sixth derivative has at most $2\cdot3\cdot4\cdot5\cdot6\cdot7=5040$ such histories before reordering. Integrate the tree from its leaves. An edge of species $i$ costs $J_i$. With $e_i$ edges of species $i$ there are $6-2e_i$ final fields of that species.

Move all bosons past the fermions and normal order them. Each of $j$ commutator contractions costs at most $B_b$ by Cauchy–Schwarz. Use the annihilator estimate on both sides of the expectation, leaving $d=6-2e_b-2j$ boson factors in the bound. Products of fermion norms supply the other factors. The contribution to the error **per mean initial donor**, in absolute value, is at most

$$
 \frac{\prod_i J_i^{e_i}}{f}
 B_a^{3-e_a} B_c^{3-e_c} B_b^j
 (J_b\sqrt{B_aB_c})^d \frac{d!}{(6+d)!}|t|^{6+d}.
$$

The last factor comes from integrating $|u|^d$ against the Taylor remainder kernel $(|t|-|u|)^5/5!$. The mixture inherits the same bounds.

[words.py](words.py) enumerates the ordered paths, then recomputes their histogram by splitting the word into subtrees and interleaving their expansions. Normal-ordering choices for $j=0,1,2,3$ give counts $5040,4656,768,32$. The code sums the bound in exact arithmetic with coefficients in $\mathbb Q(\sqrt{27})$. After division by $|t|^4$ the result increases with $|t|$. At the endpoint above it stays strictly below $377/324$, a conservative lower bound on the magnitude of the fourth coefficient in both cases. Thus the two signs hold independently of the infinite-series estimate.

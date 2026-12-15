# A finite box can give the wrong sign at sixth order

[Overview](README.md) · [Common proof](window.md) · [Graph enumeration](diagrams.py) · [Exact extrapolation](sixth.py) · [Stronger time bounds](radius.md)

For the two resonant models at quarter filling, write the mean per initial donor as $Y_m=t^2+c_4t^4+c_6t^6+\cdots$. The single shared boson in the [smallest box](ladder.md) gives a positive $c_6$. **Every larger allowed box has a negative $c_6$ in B.** The fourth coefficient remains positive. In F the sixth coefficient is positive throughout. The sign at sixth order tests a different question from the sign at fourth order. It indicates whether the quartic approximation initially underestimates or overestimates production.

| Side $m$ | $c_6$ in B | $c_6$ in F |
|---|---:|---:|
| 4 | $701/180$ | $2339/180$ |
| 8 | −0.225026 | +3.567465 |
| 12 | −0.499757 | +2.618822 |
| 16 | −0.568783 | +2.333837 |
| Limit | $-21970651608457/34398535680000$ | $68825555569271/34398535680000$ |

For $m\ge8$ in the specified sequence the coefficients satisfy $-1<c_{6,B}<-1/5$ and $2<c_{6,F}<4$. The [remainder estimate](radius.md) proves these signs relative to the quartic prediction for $0<|t|\le 0.0025$, and uses the uniform magnitude bound to extend the quadratic comparison through $0.04$.

## Counting signed processes

Use the same interaction and normalization as [window.md](window.md). In its connected momentum sum at order $2s$, now keep all the signs.

1. A minus vertex annihilates both daughters and a plus vertex creates both. In the final word of $2s$ vertices index positions from zero. If the root $[H_I,N_c]$ ends at position $l$, exactly $l$ of the other insertions were on the left. Flat resonance makes their integrals identical. The multiplicity is $\binom{2s-1}{l}$, the sign from right insertions and $i^{2s}$ is $(-1)^{2s-1-l+s}$, and the root has sign plus for a minus vertex and minus for a plus vertex.
2. Match each annihilated daughter to a later creator, independently for each species. Match donors by all permutations. Each crossing of fermion contraction arcs contributes a minus sign, using fermion slots $(a^\dagger,c)$ and $(c^\dagger,a)$ at minus and plus vertices. A donor creation before annihilation contributes $f_q$ and the reverse contributes $1-f_q$. Expand the latter by inclusion and exclusion **before factoring over axes**, so a three-dimensional occupation occurs only once. Let $I$ contain all labels at which a factor $f_q$ is used.
3. Label each plus vertex by its narrow partner. The wide and donor matchings are now permutations $w,a$ from minus to plus. Canonicalize by simultaneous relabeling. The program checks that disconnected terms cancel and finds eleven distinct nonzero labeled types after combining B and F at $s=3$.
4. In units of grid points let $k_i$ denote the narrow momentum and $q_i$ the donor momentum at minus vertex $i$. Its wide momentum is $q_i-k_i$. At the other end of that wide line, conservation imposes
$$
 q_{a^{-1}(w(i))}=q_i+k_{w(i)}-k_i.
$$
Enumerate the narrow momenta. Each cycle of $a^{-1}w$ must have zero net increment. Start one donor momentum per cycle at a label in $I$, guaranteed by the cycle argument in the common proof. Sum it over the input band and propagate the recursion. Other donor momenta may leave the input band. Enforce the band at every label in $I$.
5. Multiply the three squared profiles per minus vertex, one per whole line. Let $A_m$ be that one-axis sum divided by $m^{s+1}$. The graph contributes its signed multiplicity times $f^{\# I-1} A_m^3/(2s)!$ in three dimensions. In one dimension use $A_m$ in place of its cube.

[diagrams.py](diagrams.py) checks orders two and four against the separate overlap formula and order six against both the small-box ladder and [direct one-dimensional evolution](fock.py). At $m=8$, $f=1/2$ in one dimension, the sixth coefficients of the **total** mean are $-3889/2560$ and $20743/23040$.

## Why fourteen samples suffice

The reduction to finitely many grids needs a degree bound. Put $m=4r$ with positive integer $r$. On each axis the $3s$ line momenta satisfy signed incidence equations of a connected graph and interval restrictions. Cut each interval at every profile breakpoint, at zero and at input band endpoints as needed. All boundaries are integer multiples of $r$. At $r=1$ every closed cell is a bounded integral polytope of dimension at most $3s-(2s-1)=s+1$. To see integrality, free edges at a vertex cannot contain a cycle, since one could perturb a circulation in either direction. The remaining forest with integer boundary values is solved by leaf elimination. Open faces are removed by inclusion and exclusion.

On a cell each squared multiplier, after multiplying by $m$ for the donor or narrow line and by $3m$ for the wide line, is a nonnegative integer linear form $\ell_e$ in the momenta and $r$. Replace its weight by the count of integer marks $0\le y_e<\ell_e$. This introduces $3s$ coordinates. The closed lifted cell at $r=1$ is still integral. At a vertex all marks must be at endpoints. A nonvertex base point would decompose into a convex combination that lifts with the same endpoint choices. Again remove unwanted faces. By the ordinary Ehrhart theorem the mark count is a polynomial in positive $r$ of degree at most $(s+1)+3s=4s+1$. For background on weighted lattice sums see [Baldoni et al.](https://arxiv.org/abs/1011.1602).

Undo the integer scaling and normalized sums. Then $r^{4s+1}A_{4r}$ is a polynomial of degree at most $4s+1$. At $s=3$, [sixth.py](sixth.py) uses exact forward differences at $r=1,\ldots,14$ and checks a further grid at 15. It cubes each polynomial **after** interpolation. Combining the graphs gives $c_6=P(r)/r^{39}$. The leading coefficient gives the limit. In the variable $x=r-2$, for B the coefficients of $-P(x+2)$ lie strictly between those of $(x+2)^{39}/5$ and $(x+2)^{39}$. For F the corresponding bounds on $P(x+2)$ use multipliers 2 and 4. The script checks every coefficient by rational comparison. This proves the stated bounds on the whole half-line $x\ge0$.

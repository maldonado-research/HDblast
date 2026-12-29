# Does a nearly balanced exchange preserve pair production?

[Study](README.md) · [Correlations](correlations.csv) · [Radial computation](exchange.py) · [Cartesian computation](cartesian.py) · [Arithmetic checks](scattering.py)

**No, in the channel tested here.** For one released pulse, the forward and inverse contributions differ by only 0.14% of the forward term, yet they act together to break the even-count rule. This is a calculation of the onset of exchange. The strength of the interaction on a physical wall is unknown.

## A candidate interaction after release

Take the same $1+4+9$ real oscillators with annihilators $a,b_i,c_\alpha$ at conformal frequencies 1, 2, 3. Let $t_n$ count all particles at level $n$. After the switch use the free Hamiltonian $H_f=t_1+2t_2+3t_3$. Consider the additional term $\kappa(\eta)V$,

$$
 A=a^\dagger\sum_{\alpha=1}^9 c_\alpha^\dagger B_\alpha,\qquad
 B_\alpha=\sum_{i,j=1}^4 T^\alpha_{ij} b_i b_j,\qquad V=A+A^\dagger .
$$

Use a real trace-orthonormal basis of symmetric traceless $4\times4$ tensors $T^\alpha$. The scalar harmonics on the three-sphere at these frequencies are the constant, four coordinates and nine traceless quadratics. Hence the scalar contraction is rotation invariant. In a local quartic field term the angular integral of the constant times two coordinates times a traceless quadratic is proportional to $T^\alpha_{ij}$, by rotational invariance of the fourth coordinate moment. We absorb normalization into $\kappa$. Isolating just this resonant term is a model choice. A local action would generally supply other channels. The short available time precludes assuming that all nonresonant terms average away.

Each forward event converts two quanta of frequency 2 into one of frequency 1 and one of frequency 3. Thus $[V,H_f]=[V,t_1+t_2+t_3]=0$. Every fixed free-energy subspace has finite dimension. The evolution on each such block is unitary with interaction-picture propagator $\exp(-i\theta V)$, $\theta=\int\kappa\,d\eta$. This also defines a direct sum on the field space. The quartic truncation need not be bounded below as a full Hamiltonian on unrestricted occupations. Treat it as a finite-duration effective exchange. The initial expectation of $V$ vanishes by parity and is conserved, so switching this term has zero **mean** work in the prescribed model. This statement gives no bound on apparatus fluctuations or local stresses.

## Two different leading coefficients

Each preparation is even in $t_1$. Conjugation by that parity flips $V$, so both the mean count and the odd probability are even functions of $\theta$. Write

$$
 F=\langle A^\dagger A\rangle,\qquad I=\langle AA^\dagger\rangle,\qquad C=\langle A^2\rangle .
$$

Expanding the count by the double commutator and projecting the first-order amplitude onto the odd subspace gives

$$
 \Delta\langle t_1\rangle=(F-I)\theta^2+O(\theta^4),\qquad
 \Pr(t_1\ {\rm odd})=(F+I+2\mathop{\rm Re} C)\theta^2+O(\theta^4).
$$

The changes of $t_2,t_3$ are respectively $-2$ times and once the change of $t_1$, exactly. These coefficients are neither probabilities nor constant rates. Finite oscillator-basis states embedded at the reference frequencies have all polynomial moments finite. Expanding within each energy block and bounding remainders by powers of the free energy justifies the expansions for those preparations.

Averaging **independent phases at different levels** kills $C$ and preserves $F,I$. A common free-time shift preserves all three since $A$ is resonant. Consequently a phase average that erases the anomalous two-point functions can still leave the parity response intact. Cauchy–Schwarz gives $|C|^2\le FI$. With a different interaction phase the interference may also suppress the odd probability.

Any product Gibbs state at a common temperature is a function of $H_f$, and so is any probability mixture of such states. All their count probabilities remain invariant at every $\theta$. For them $F=I$ whenever finite. They generally start with odd weight, so the formula above for the growth of odd probability from zero does not apply. Vanishing exchange alone cannot establish thermality. For instance a state diagonal in both total particle number and free energy and proportional to identity on their joint eigenspaces also stays unchanged.

## Computing the stimulated terms without assuming factorization

Before exchange the field is a singlet under independent orthogonal transformations within each level. Its different levels can be strongly correlated. Put $S_n=\sum_i a_{ni}^2$ in the free basis. The completeness projector is

$$
 \sum_\alpha T^\alpha_{ij}T^\alpha_{kl}
 =(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/2-\delta_{ij}\delta_{kl}/4 .
$$

Hence $\sum B_\alpha^\dagger B_\alpha=t_2(t_2-1)-S_2^\dagger S_2/4$. On a four-component radial singlet $S_2^\dagger S_2=t_2(t_2+2)$. Commuting the pairs adds $9t_2+18$ to the sum for reverse order. Projecting the level-three bilinears between singlets replaces $c_\alpha^\dagger c_\beta$ by $\delta_{\alpha\beta}t_3/9$ and $c_\alpha^\dagger c_\beta^\dagger$ by $\delta_{\alpha\beta}S_3^\dagger/9$. Thus

$$
 \begin{aligned}
 F&=\tfrac34\langle(1+t_1)(1+t_3/9)t_2(t_2-2)\rangle,\\
 I&=\tfrac34\langle t_1(t_3/9)(t_2+4)(t_2+6)\rangle,\\
 C&=\tfrac1{12}\langle a^{\dagger 2} S_3^\dagger S_2^2\rangle .
 \end{aligned}
$$

The **p** and **m** columns with suffix $j$ contain the joint expectations of $(1+t_1)(1+t_3/9)t_2^j$ and $t_1(t_3/9)t_2^j$. For $t_2^2$ and $S_2^2$ the computation includes a pair excursion beyond the stored basis. The second implementation resolves selected Cartesian oscillators in each radial state, transforms their ladder operators to free frequencies and evaluates both pair directions directly. By the separate initial symmetries all nine components contribute equally, so it suffices to use $T_{12}=T_{21}=1/\sqrt2$ for one component. Both representations agree to better than $10^{-9}$ on the saved preparations. The radial formulas cease to apply once exchange populates nonsinglets.

## Numerical results at duration 0.15

| Full grid | Forward $F$ | Inverse $I$ | Net $F-I$ | Odd coefficient | Odd after independent phase erasure |
|---|---:|---:|---:|---:|---:|
| Ground control | 33.59632 | 33.72625 | −0.12994 | 134.64442 | 67.32257 |
| Centered | 8.84481 | 8.95864 | −0.11383 | 35.60540 | 17.80346 |
| Offset | 52.43624 | 52.36277 | +0.07347 | 209.58721 | 104.79901 |

The offset net coefficient changes from +0.12085 on **three** to +0.14181 on **adapt**, +0.08177 on **large** and +0.07347 on **full**. Its sign agrees in this scan. A small relative change to either large term could change it. The offset odd coefficient changes from 209.16 on **adapt** to 209.59 on **full**. No bound on omitted physical levels follows.

The **independent** column replaces the joint field by a product of its exact level marginals. That changes the full centered net coefficient from −0.11383 to +1.81952, reversing its sign. It changes the offset result to +9.12494. **product_thermal** takes independent Gibbs oscillators matching each level's mean separately. The resulting offset value is −0.57266. These comparisons explain why a kinetic equation based only on mean occupations can misidentify the direction of transfer.

The [finite-area analysis](finite.md) extends the parity result beyond the onset expansion. The exchange destroys the exact single-mode parity protection while conserving total particle number. It cannot provide chemical equilibration by itself. To relate it to cosmology requires deriving the coupling, evolving the competing channels beyond this short-time expansion, and comparing relaxation with the [remaining expansion time](clock.md).

# An independent check with fourteen oscillators

[Run the check](fock.py) · [Moment calculation](rates.py) · [Exact singlet evolution](block.md)

The quadratic term can vanish even when a later signal is present. Take three levels, with $z_1=0.25$, $z_2=0.20$ and $z_3=\pm0.16$. All initial number probabilities agree. The second column below measures the response summed over the whole state. The last column measures a **joint** probability in one sector. Time is defined by $e^{-ith}$.

| $z_3$ | $\lim_{t\to0}\Pr(N_1\text{ odd})/t^2$ | $\operatorname{Var}(h)$ | $\Pr(C=4,E=8,N_1\text{ odd})$ at $3\pi$ |
|---|---:|---:|---:|
| $+0.16$ | 0.01520403819 | 0.77772837686 | 0 |
| $-0.16$ | 0 | 0.76252433867 | 0.00162620688 |

Both have $\langle h\rangle=0.29605138508$, $\operatorname{Cov}(h,C)=0.74265903594$ and $\operatorname{Cov}(h,E)=1.66909075042$. These are synthetic tests with a strict frequency cutoff $M=3$. Higher harmonics can open additional channels. The time $3\pi$ illustrates the dynamics of the resonant model.

## How the cancellation works

Use a uniform unit four-vector $X$ and nine real symmetric traceless matrices $D^m$ orthonormal under the trace inner product. The real harmonics times $\sqrt{\Omega}$ are $1$, $2X_a$ and $\sqrt{12}X^{\mathsf T}D^mX$. Label their creators $d^\dagger,b_a^\dagger,c_m^\dagger$ respectively. The only channel changing the parity of $N_1$ is $1+3\leftrightarrow2+2$. Its angular tensor including the frequency denominators is $D^m_{ab}/3$.

Write $x=z_1z_3$ and $y=z_2^2$. Apply the ladder relation $a_i|\psi\rangle=\bar z_{n_i}a_i^\dagger|\psi\rangle$. The commutator $[b_a,b_b^\dagger]=\delta_{ab}$ drops out by tracelessness. The two directions produce the same vector,

$$
 P_{\rm odd} h|\psi\rangle
 =\overline{x+y}\sum_{mab}\frac{D^m_{ab}}{3}
 d^\dagger c_m^\dagger b_a^\dagger b_b^\dagger|\psi\rangle.
$$

In its squared norm the two cross pairings of vector indices both give $\sum_{mab}(D^m_{ab})^2/9=1$. Pairings on one side vanish by the trace. With $f_n=1-|z_n|^2$ the quadratic coefficient is

$$
 K_2=\frac{2|x+y|^2}{f_1 f_2^2 f_3}.
$$

The rest of $h$ preserves every level population. Its action on the initial state is orthogonal to the odd component, and each fixed population has only an overall initial phase. This explains why the variance changes by precisely the change in $K_2$. Affine phase rotations $z_n\mapsto e^{i(A+Bn)} z_n$ leave all these tests invariant.

## Computing the moments from occupation vectors

Run `python3 -IB fock.py` with NumPy. The angular integral is evaluated on each Cartesian monomial. Odd powers of any coordinate integrate to zero. For total degree $2s$ the average of $\prod X_i^{2r_i}$ is $\prod(2r_i-1)!!/[4\cdot6\cdots(2s+2)]$. The code builds all 435 nonzero operator terms with $i\le j$, $k\le l$ and equal pair energies. Their weights in $h$ are $2T_{ijkl}/[(1+\delta_{ij})(1+\delta_{kl})]$.

For each oscillator the input Fock amplitudes obey $u_{2r}=\bar z_n\sqrt{(2r-1)/(2r)}u_{2r-2}$, with odd entries zero. Apply up to two lowering and two raising operators. Each term gives a product of fourteen resulting vectors. Its overlap with another term is the product of their single-oscillator overlaps. Grouping terms by fourteen output parities skips exact zeros and isolates the odd homogeneous component. This computation uses neither angular multiplicity formulas nor a Wick expansion.

Let $G_{AB}=\langle A\psi|B\psi\rangle$ for $A,B$ in $I,h,C,E,N_1,N_2,N_3$. The covariance matrix is $S_{AB}=\operatorname{Re}(G_{AB}-G_{AI}G_{IB})$. This gives the variance and both covariances directly. The residual variance after fitting a list of charges $Q$ is

$$
 S_{hh}-S_{hQ} S_{QQ}^+ S_{Qh}.
$$

We check the `reduced` result with $Q=(C,E)$. As an algebraic check, using all three populations gives the `four` result. Each occupied level supplies one rotationally invariant two-excitation fluctuation in the squeezed basis, spanned by its centered population. Empty levels have zero two-excitation coefficient here. Individual populations need not be conserved, so only the first fit uses conserved charges.

Nine cases include a vacuum, single occupied levels, cancellation, detuning, complex phases, an affine rotation and a large squeeze with $|z_1|=0.95$. Agreement with [the level sums](rates.py) is checked at absolute tolerance $5\times10^{-13}$ plus relative tolerance $10^{-12}$.

### Truncation checks

In the normalized two-particle basis the matrix entries are $2T_{ijkl}/\sqrt{(1+\delta_{ij})(1+\delta_{kl})}$. At pair energies 2, 3 and 4 the code verifies projectors of ranks 1, 4 and 10. At energies 5 and 6 the clipped matrices have fractional eigenvalues $1/2$ and $1/5,1/3$ respectively. All five blocks are positive contractions. Since $h$ sums this operator over particle pairs, its norm at count $C$ is at most $\binom C2$.

Keep local input occupations through $L$ and allow two extra output quanta. Every omitted input has $C\ge L+2$. For $r=\max|z_n|$, the total fourth moment in that tail satisfies

$$
 \sum_{c\ge L+2} c^4\Pr(C=c)
 \le (L+2)^4 s^{-L-2}\langle s^C\rangle
 \le (L+2)^4 s^{-L-2}(1-r^2s^2)^{-7}
$$

when $rs<1$ and $c^4s^{-c}$ decreases throughout the tail. This bounds the squared norm of $h$ applied to the discarded input. With $(L,s)=(128,3)$ for $r\le0.25$ and $(4096,1.04)$ for the large squeeze, the bound is below $1.1\times10^{-44}$ in both cases. It concerns local occupation truncation at fixed $M$.

## Checking finite time before reducing by symmetry

The script enumerates all 170 number states with $C=4$, $E=8$ at $M=3$. Applying the four ladder operators term by term constructs the full matrix. The two even initial components define the endpoint directions $U,W$ of the [block calculation](block.md). The odd projection of $hU$ defines $V$. For the three orthonormal columns $X=(U,V,W)$ the program verifies

$$
 hX=X\begin{pmatrix}
 14/3 & \sqrt8/3 & 0\\
 \sqrt8/3 & 5 & \sqrt{2/3}\\
 0 & \sqrt{2/3} & 4
 \end{pmatrix}.
$$

With vacuum probability $p_0=\prod f_n^{n^2/2}$ the input coordinates are $\sqrt{p_0}(3\bar x/2,0,\sqrt3\bar y)$. The script diagonalizes the **full** matrix and checks the joint odd probability $8p_0|x-y|^2/25$ at $3\pi$. A complex case checks the cubic probability coefficient $-4p_0\operatorname{Im}(x\bar y)/3$, sensitive to the conjugation convention.

When $x=-y$, the two endpoint energies differ by $2/3$. The first action of $h$ has zero odd component and the second has squared odd norm $8p_0|y|^2/9$. For the real cancelling example the joint probability therefore starts at $(2/9)p_0|z_2|^4 t^4+O(t^6)$. This sector alone guarantees a later signal. A zero in this sector leaves other sectors unconstrained.

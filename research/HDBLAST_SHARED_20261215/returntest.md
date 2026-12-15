# Why returning fermions require phases

[Study guide](README.md) · [Weakening interactions](exposure.md) · [Independent quantum calculation](returntest.py)

**Two rotations with the same one-step transition probabilities can support different long-run boson counts.** In this example the mean tends to 1 or 1.5 at donor filling $f=1/2$. Dephasing both rotations in the slot basis removes the difference. This gives a way to test assumptions about how many fermion states actually participate.

## Three reusable slots

Each step brings a fresh donor with independent occupation probability $f$. The shared boson and the three degenerate fermion slots start empty. Use the resonant rotation
$$
 U=\exp[-i\theta(a\ell^\dagger b^\dagger+\mathrm{h.c.})],
 \qquad \theta=\pi/64 .
$$
Here $a$ annihilates the donor, $\ell$ annihilates slot zero and $b$ annihilates the boson. Trace out the donor. Apply a fixed one-particle unitary $R$ to the slots, represented on occupied sets by the determinants of the corresponding submatrices. All three modes return to the next step. There are no fresh outgoing modes.

The boson count equals the total slot count $m$ at every step. Thus $0\le m\le3$ and the boson ket is implicit in the slot bit string. In the order donor, slot zero, slot one, slot two, the donor exchange has amplitude $+i\sin(\theta\sqrt{m+1})$ in both directions between a filled donor facing an empty slot at $m$ and an empty donor facing a filled slot at $m+1$. The off-diagonal sign follows from the chosen order $a\ell^\dagger$. States in which donor and slot agree stay fixed.

Use $\mathbf 1=(1,1,1)^T$ and the matrices
$$
 G=\tfrac23\mathbf 1\mathbf 1^T-I,\qquad S=\mathrm{diag}(1,1,-1).
$$
Compare $G$ with $SG$. The minus sign on the third row changes only the signs of minors. Consequently complete dephasing after each rotation makes their count laws identical for all steps. Under coherent return, $w=(0,1,-1)^T/\sqrt2$ obeys $Gw=-w$ and is orthogonal to the coupled slot $e_0$. It stays empty. For $R=SG$, the determinant of $[e_0,R e_0,R^2 e_0]$ is $-8/9$, so all three modes participate.

## Results

The entries below are mean boson counts at $f=1/2$. The cyclic control permutes the slots $0\to1\to2\to0$. The uniform control randomizes phases and permutes slots independently after each collision, giving equal probabilities within each fixed-number sector.

| Return rule | 1,000 steps | 10,000 steps | 100,000 steps | Limiting count law |
|---|---:|---:|---:|---|
| Coherent $G$ | 0.721790 | 0.999991 | 1.000000 | Binomial$(2,1/2)$ |
| Coherent $SG$ | 0.915034 | 1.499923 | 1.500000 | Binomial$(3,1/2)$ |
| Cyclic permutation | 0.948100 | 1.499986 | 1.500000 | Binomial$(3,1/2)$ |
| Dephased $G$ or $SG$ | 0.947778 | 1.499986 | 1.500000 | Binomial$(3,1/2)$ |
| Uniform mixing | 0.947457 | 1.499986 | 1.500000 | Binomial$(3,1/2)$ |

With every donor occupied, the coherent means at 1,000 steps are 1.549569 for $G$ and 2.083262 for $SG$. They approach 2 and 3 respectively.

## Convergence for coherent return at fixed angle

The following argument works for a finite number $D$ of reusable slots. The only modes reachable from the empty start are in the span of the iterates of the coupled slot. For the angle $\pi/64$, assume this span has dimension below 4,096. At the boundary an exact zero of the sine prevents reaching count 4,096 from below. With partially filled donors and a noncyclic input direction, the total occupation in the orthogonal complement is conserved. Thus an equilibrium independent of the initial state on the entire slot space requires cyclicity, meaning the span fills that space.


Let $d$ be the dimension of the span of $R^j e_0$, $j\ge0$. Its orthogonal complement never receives a particle. Work on the Fock space of these $d$ accessible modes with the boson ket understood. Density matrices from the empty start are block diagonal in $m$. For $0<f<1$ the product of $d$ Bernoulli occupations at filling $f$ is a faithful stationary state. Indeed the donor and the coupled mode have equal weights on either side of each exchange, and the rotation preserves the uniform law within each number sector.

Here is a check of uniqueness and convergence on the number-preserving algebra. Write the four Kraus matrices as $K_{ji}=\sqrt{p_i}\,\Gamma(R)\langle j|U|i\rangle$, with $p_1=f$, $p_0=1-f$ and $\Gamma(R)$ the slot rotation. Suppose the Heisenberg channel satisfies $\Phi(X)=\sum K^\dagger X K=\lambda X$ with $|\lambda|=1$. Then
$$
 \sum (XK-\lambda KX)^\dagger(XK-\lambda KX)=\Phi(X^\dagger X)-X^\dagger X .
$$
The stationary expectation of the right side vanishes. Faithfulness forces each $XK=\lambda KX$. Applying this also to $X^\dagger$ shows that $X$ commutes with $K^\dagger K$ for each Kraus matrix. Put $n=\ell^\dagger\ell$ in slot space, and write $M$ for total slot number. The lowering block has $K^\dagger K=(1-f)n\sin^2(\theta\sqrt M)$ with support exactly $n$. Thus $X$ commutes with $n$. Remove donor weights from the two no-exchange blocks. On $1-n$ the block for an empty donor is just $\Gamma(R)$, while on $n$ the block for a full donor is $\Gamma(R)$. Combining these restrictions proves $X\Gamma(R)=\lambda\Gamma(R)X$. This does not require a positive or invertible cosine.

Cancel the rotation in the other identities. Since $X$ preserves number, the nonzero sine factors multiplying slot creation and annihilation cancel sector by sector. Therefore $X$ commutes with these operators at $e_0$ and, via the rotation identity, at every $R^j e_0$. The accessible creation and annihilation operators generate the full matrix algebra, so $X$ is scalar and the only peripheral eigenvalue is 1. Powers of the unital channel are bounded, excluding nontrivial Jordan blocks there. This proves convergence to the stated stationary law.

At $f=1$ the mean count increases by the probability of conversion. That increment tends to zero because the mean is bounded. Every subsequential limiting state and its entire forward orbit must then have slot zero full, since every allowed forward sine factor is nonzero. On such states the collision acts trivially, leaving only the rotation. The inverse orbit of the coupled slot spans the same accessible space, so the sole limit is complete filling.

For the dephased and uniform controls at $0<f<1$, each allowed particle number communicates with its neighbors and the vacuum has a self-loop. The nonzero minors at each size of $G$ and $SG$ allow all configurations within a fixed sector to communicate. The same Bernoulli state is stationary. At $f=1$ every nonfull number sector eventually permits another forward transfer.

## Interpretation and related work

For partially filled donors at the stationary state, the oscillator has a binomial count law, since the occupation of the oscillator is constrained to equal the fermion count. The joint state is proportional to the identity within each accessible count sector with a factor $[f/(1-f)]^m$. At zero chemical potential this corresponds on the constrained space to $0.5\beta=\log((1-f)/f)$. Above half filling this would be an inverted finite system. It cannot describe an unconstrained oscillator in a positive-temperature bath.

The role of the one-particle orbit has precedents in [Hamza and Joye](https://arxiv.org/abs/1611.07477) and [Raquépas](https://arxiv.org/abs/1902.03703) on fermionic quantum walks. [Andreys](https://arxiv.org/abs/1903.08223) gives a related controllability criterion for continuous-time quadratic fermionic systems. See also [Rahaman](https://arxiv.org/abs/1701.06205) on multiplicative domains and peripheral spectra. Here an oscillator supplies a number-dependent rotation angle. The proof above treats that angle directly. We make no claim of priority for the general connection between accessibility and relaxation.

## Reproduction

Run **python3 -I -B returntest.py** with NumPy. The script constructs the interaction with Jordan–Wigner signs, checks its exponential against the exact two-state rotations, builds the four donor blocks and powers the resulting channel on the 20 number-preserving matrix entries. It checks stationarity, trace, positivity, the unoccupied direction of $G$ and an independent birth and death chain for uniform mixing. At 100,000 steps all reported count laws agree with their limits within $2\times10^{-9}$ in the numerical checks. Roundoff limits the precision of this comparison. The asymptotic argument does not rely on that tolerance.

The rotating slots and renewed donors are prescribed. This example does not derive a return process, a scattering rate or thermalization in an expanding universe.

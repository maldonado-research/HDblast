# Initially empty higher harmonics

[Study](README.md) · [Three-level vertex](local.md) · [Level-two tests](obstruction.md) · [Cartesian check](extension.py)

Two questions have different cutoff requirements. The sector argument below permits all angular levels. The perturbative test uses the normally ordered local vertex from the three-level calculation, keeping **complete levels through a finite cutoff** $n_{\max}\ge5$. All levels above three start in vacuum.

## What symmetry alone protects

Assume each joint sector of $(N,E)=(\sum_n t_n,\sum_n n t_n)$ retains its weight and the field stays in the rotational singlet subspace. A closed unitary commuting with both charges and rotations suffices. Covariance of a reduced noise channel alone need not preserve singlet support.

At $E-N=2$ the only partitions of angular degree are $1+1$ and $2$. The latter is a single nonscalar excitation. The former has the unique level-two singlet $s$ of the [population test](obstruction.md), so $p_s\ge\sum_N p_{N,N+2}$ still holds.

The initial support has $E-N$ even. Odd $t_2$ therefore requires another odd angular degree $\ell=n-1\ge3$. Its rotation representation has spins $(\ell/2,\ell/2)$ under the double cover of $SO(4)$. Coupling to a singlet requires at least $\ell$ more angular degrees by the spin triangle inequality. At $N=2$ a singlet requires equal levels. Thus

$$
 \Pr(t_2\ \mathrm{odd})\le 1-\Pr(E-N\le4\ \text{or}\ N\le2).
$$

The bound permits nonzero odd weight. In particular, degrees $1,2,3$ couple to a scalar and a fourth particle can occupy degree zero.

## Resonant odd counts at level one

For the following comparison make initial and final joint measurements of $(E,N)$, retaining interference within each sector. Use weak-pulse probability coefficients as in [the local test](local.md). Write $(x,t,z)=(t_1,t_2,t_3)$ and use expectations over the initial radial occupations. Let $R$ be the three-level resonant odd-$x$ coefficient, including endpoint interference.

With $\Delta(E,N)=(0,0)$ a quartic vertex must annihilate and create two quanta. The incoming energy is at most six. Only two additional processes can give odd $x$,

$$
 2+3\longrightarrow1+4,\qquad 3+3\longrightarrow1+5 .
$$

The allowed $3+3\to2+4$ leaves $x$ even. Higher-level annihilators kill the input vacuum. The two new final states and the old channel are mutually orthogonal by the occupations above three. Within each new channel distinct input triples produce distinct final triples. Thus the enlarged coefficient is

$$
 R_{\rm all}=R+\langle X+Y\rangle,\qquad
 X=(x+1)tz,\qquad Y=\frac{2}{11}(x+1)z(z-2).
$$

To fix normalization write $D_{nmp}$ for the tensor of angular averages of three real orthonormal harmonics. The level-$n$ addition kernel in average measure is $n\sin(n\gamma)/\sin\gamma$ at separation $\gamma$. Squaring and summing the triple integrals gives $\|D_{nmp}\|^2=nmp$ whenever $p=|n-m|+1,|n-m|+3,\ldots,n+m-1$, and zero otherwise. Indeed the product of the two sine ratios expands into the sum over precisely these $p$, orthonormal under $(2/\pi)\sin^2\gamma\,d\gamma$.

For $X$ the squared vertex prefactor is $24^2/(16\cdot2\cdot3\cdot1\cdot4)=3/2$. Multiply by $x+1$, the tensor norm squared $24$ and radial single-particle factors $t/4,z/9$. For $Y$ the squared prefactor is $12^2/(16\cdot3^2\cdot1\cdot5)=1/5$. The squared tensor norm is $45$. The level-three index pair in $D_{335}$ has zero trace by the constant diagonal addition kernel. On a radial input of dimension $d$ and count $z$, the pair norm squared per unit traceless symmetric tensor is $2z(z-2)/[d(d+2)]$. This follows by subtracting the trace contribution $z(z+d-2)/d$ from $z(z-1)$ and dividing by $(d-1)(d+2)/2$. Put $d=9$ to obtain $Y$.

## Two further competitors

The original outcome at $\Delta(E,N)=(4,2)$, radial and with higher levels empty, keeps its coefficient $L$. At $\Delta(E,N)=(-2,0)$ require odd $x$. The outgoing pair energy is at most four. The only possible shift is $(1,0,-1)$, and the spectator level can be two or three. A spectator at one gives zero by angular averaging. Omitting $a^\dagger$ and the common phase, the two amplitudes use

$$
 \sqrt{3}\sum_{ij\alpha} (D_{223})_{ij\alpha} b_i^\dagger b_j c_\alpha,\qquad
 \frac1{\sqrt3}\sum_{\alpha\beta\gamma}(D_{333})_{\alpha\beta\gamma}
 c_\alpha^\dagger c_\beta c_\gamma .
$$

The first leaves a traceless pair in level two and the second leaves level two radial. Hence even with equal final occupations they cannot interfere. Distinct input triples again have distinct outputs. Their squared norms including $a^\dagger$ are respectively

$$
 X'=\frac{t+4}{3} X,\qquad Y'=\frac{3(z+9)}{13}Y .
$$

For a direct derivation let $S^\dagger$ be the radial pair creator in $d$ dimensions. For a symmetric traceless tensor $T$ of degree $\ell$ write $H_\ell$ for its creation polynomial. Commuting the pair through the polynomial gives

$$
 \|(S^\dagger)^j H_\ell|0\rangle\|^2
 =4^j j!(d/2+\ell)_j\,\ell!\,\|T\|^2
$$

with rising factorial. Acting on $(S^\dagger)^{t/2}$, the $b^\dagger b$ contraction leaves $t(S^\dagger)^{t/2-1}H_2$. Its squared norm relative to input is $t(t+4)/12$ per unit tensor. Multiply by $3\cdot12\cdot(z/9)(x+1)$. For the second vertex all traces of $D_{333}$ vanish. The $c^\dagger c c$ contraction leaves $z(z-2)(S^\dagger)^{z/2-2} H_3$. Substitute $d=9$, $\|T\|^2=27$ and multiply the relative squared norm by $(x+1)/3$. A term with too few quanta is zero.

For a nonnegative switch supported in a conformal interval of length at most $0.36$, the normalized Fourier amplitude at detuning two is at least $\cos(0.36)$. Whenever $X$ or $Y$ is nonzero the corresponding even input count satisfies $t\ge2$ or $z\ge4$. Adding the two disjoint competing outcomes therefore gives

$$
 L_{\rm combined}\ge
 6\cos^2(0.72)R+\cos^2(0.36)\langle 2X+3Y\rangle
 \ge 2\cos^2(0.36)R_{\rm all}.
$$

The last factor exceeds 1.75. These are selected coefficients in a measurement protocol. The estimate does not bound a net transfer or the response of a coherent input without the initial measurement. For each finite input sector a sufficiently large occupation cutoff includes every one-vertex output. The selected matrix elements stabilize at harmonic cutoff five. A full infinite-mode calculation of the switched vertex, including the other nonresonant processes, requires ultraviolet control.

Run **python3 -IB extension.py** beside **local.py**. The check integrates coordinate monomials on the unit three-sphere with exact rationals. It uses one normalized zonal harmonic at each vacant level and multiplies its squared contribution by the degeneracy, valid by rotational invariance. Cartesian contractions test all four coefficients and the vanishing interference for 24 radial inputs.

# The packet average at large separation

[Overview](README.md) · [Numerical replay](cascade.py) · [Single-slab channels](../HDBLAST_PARTITION_20261215/late.md)

The estimated guided probability is **$1.21364\times10^{-8}$ per incident packet** in the separated-slab calculation. Retaining repeated passages raises the result by 7.73% over the first pass alone. Almost all of that increase comes from the first return to slab A.

Use the flat probability density on $[4.999,5.001]$, with the unconverted state incident from the left. Both slabs have length 9.7 and share the same chain. Each flips only its own occupation bit, with $4K=M=20$ and $\delta=1/8$. The calculation below concerns the large-gap composition of the two ground-channel scattering matrices. It gives no distance at which a finite gap must approximate this limit.

| Contribution | Probability per incident packet |
|---|---:|
| First arrival at B | $1.12652371\times10^{-8}$ |
| First return to A | $8.66625003\times10^{-10}$ |
| All later arrivals combined | $4.56172\times10^{-12}$ |
| All arrivals at A | $8.66626976\times10^{-10}$ |
| All arrivals at B | $1.12697968\times10^{-8}$ |

The last two rows regroup the first three by destination. The free probabilities are about 0.00044867549 reflected and 0.99955131238 transmitted. Their sum is so close to one that subtracting it from one sacrifices precision. We also evaluate the guided amplitudes directly.

## One active bit at a time

If the other bit, the spectator, equals $b$, the single-slab energy is $e=E+b\delta$. The two incoming occupation components have wave numbers $k_a=\sqrt{M(e+a\delta)}$ for $a=0,1$. Normalize the reflection and transmission amplitudes by $\sqrt{k_{\rm out}/k_{\rm in}}$. Use the [endpoint construction](../HDBLAST_OUTGOING_20261215/method.md) with $C=X$ the two-by-two flip and spatial operator

$$
D=-\partial_x^2/M-\delta\operatorname{diag}(0,1)-\chi X .
$$

The program uses separate even and odd shifted Legendre bases. It scales each weak form by a diagonal congruence with entries $(1+T_{ii})^{-1/2}$, where $T$ is the kinetic form, and reverses this scaling on inversion. For the continuum integral it subtracts the numerical spatial poles below $-0.90$ and adds their exact chain transforms, as in the [packet solver](../HDBLAST_PARTITION_20261215/packet.py). Each pole includes the mass of both exterior tails. The lowest five spatial levels are approximately

$$
-1.059660,\quad -1.045289,\quad -1.021353,\quad -0.987872,\quad -0.944879 .
$$

A level $\beta$ contributes if $e-\beta$ lies in $[49/8,81/8]$. There are no open guides for $b=0$ in this packet and three for $b=1$. For each parity, write $s_\pm=r\pm t$ and let $g_\pm$ be the guided map for incidence from the left restricted to modes of that parity. The two-column solution checks symmetry of $s_\pm$ and

$$
s_\pm^\dagger s_\pm+2g_\pm^\dagger g_\pm=I.
$$

The factor two comes from combining the two spatial incidence directions in a normalized parity state. Right incidence reverses the sign of the odd guided amplitudes.

## Three phases for four states

Work in the order $00,01,10,11$ with A the first bit. Embed each two-by-two block on the active bit at its spectator energy to get $r_A,t_A,r_B,t_B$. Write $G_A$ for the guided map on arrivals at A from the right and $G_B$ for arrivals at B from the left. The initial state $h=|00\rangle$ cannot excite a guide at A directly. Propagation in the gap has matrix

$$
Z=\operatorname{diag}(z_0,z_1,z_1,z_2),\qquad
z_n=e^{i d\sqrt{M(E+n\delta)}} .
$$

**The two one-conversion states have exactly the same phase.** The right-moving amplitude leaving A, the return to A, and the free exits are

$$
u=(I-r_A Zr_B Z)^{-1}t_A h,\quad v=Zr_B Zu,\quad
f=r_A h+t_Av,\quad t=t_B Zu .
$$

The deficit $1-\|f\|^2-\|t\|^2$ equals $\|G_Av\|^2+\|G_B Zu\|^2$ in this composition. This also follows by conserving current at each slab and cancelling the two directions inside the gap.

For the packet average, replace the three phases by independent uniform angles. To see the averaging mechanism, every nonconstant Fourier monomial has phase $d\sum_n m_n\sqrt{M(E+n\delta)}$ for integer $m\ne0$. The first three derivatives of the three square roots form an invertible matrix at each energy. After removing nonzero factors it is a Vandermonde matrix on $(E+n\delta)^{-1}$. Hence the phase function divided by $d$ is nonconstant and analytic. Its derivative has only finitely many zeros on this compact interval. Splitting at these points and changing variables on the monotone pieces gives vanishing Fourier integrals by the Riemann–Lebesgue lemma. For continuous composition data with uniformly convergent reflection series, approximation by finite trigonometric polynomials suffices. This argument applies to the **energy average**. A fixed energy still has oscillating phases.

## Coherent and incoherent sums

At gap traversal $j$ every amplitude is homogeneous of degree $j$ in the three phase variables. Store the coefficients indexed by the powers of $z_0,z_2$, with the power of $z_1$ fixed by $j$. Propagation shifts these indices and reflection mixes the occupation amplitudes at each index. For every exit sum squared norms over the distinct monomials. This is the exact angle integral of the retained polynomial by orthogonality. The program stops once the remaining squared norm and its incoherent counterpart fall below $10^{-28}$. For contractive scattering this bounds the missing probability in the remaining traversals.

A first-pass comparison uses $|t_{10}(E)|^2$ for conversion and transmission at A times the guided probability for an unconverted active bit at $E+\delta$ in B. For a second comparison discard phase information after each traversal. Let $U=|r_A|^2,V=|r_B|^2$ entrywise and let $p=|t_A h|^2$ componentwise. Summed arrival populations are $(I-UV)^{-1}p$ at B and $V(I-UV)^{-1}p$ at A. Dot each with the squared column norms of its guided map and add. This incoherent model gives $1.21364238083\times10^{-8}$, extremely close to the coherent estimate $1.21364238130\times10^{-8}$.

The distinction can be seen at traversal four. The gap histories $(00,01,01,01)$ and $(10,10,00,01)$ both carry $z_0z_1^3$ and arrive at A in the same state. They interfere even after averaging. Assigning separate phases to $01$ and $10$ would lose this term. The full fourth-traversal contributions are about $1.97234\times10^{-15}$ coherently and $1.96802\times10^{-15}$ incoherently. Comparing by traversal gives a net difference of about $4.69\times10^{-18}$ across all returns. This is a numerical diagnostic within the composition model. The free deficit alone has insufficient precision to resolve it.

## Reproduction and limitations

Run `python3 -I -B cascade.py` with NumPy and SciPy. Each row below changes the Legendre basis size, continuum quadrature order and contour height, energy Gauss order, and equally spaced angular grid size per dimension. The grid solves the four-component matching system directly and checks the Fourier calculation at every energy node.

| Basis | Continuum | Height | Energy | Angles | Guided sum | Mean deficit |
|---:|---:|---:|---:|---:|---:|---:|
| 88 | 40 | 0.78 | 8 | 14 | 1.2136423813e−8 | 1.21364250e−8 |
| 98 | 52 | 0.68 | 16 | 16 | 1.2136423813e−8 | 1.21364272e−8 |
| 112 | 64 | 0.57 | 20 | 18 | 1.2136423813e−8 | 1.21364022e−8 |

In a reference run, the largest sampled reflection matrix norm was below 0.098. The largest absolute single-slab check or discrepancy between guided sum and deficit at an energy node was below $2\times10^{-13}$. The angular grid and Fourier calculation differed by less than $10^{-15}$ for each free exit and $10^{-22}$ for each guided destination. Both calculations use the same numerical slab matrices. These tests provide convergence evidence without rigorous error bounds.

# What does a short local switch put into empty modes?

[Study](README.md) · [Calculation](uv.py) · [Bounds and examples](uv.csv) · [Local vertex](../HDBLAST_BLOCKS_20261229/local.md) · [Expansion clock](../HDBLAST_PROBE_20261229/clock.md)

**The empty levels carry an unavoidable cost in this model.** Extend the local quartic vertex to the complete conformal scalar on the unit three-sphere. A real switch of nonzero area supported within 0.36 conformal time has a leading probability coefficient above **388** for creating exactly four quanta in levels $n\ge4$. Those events alone have a conformal energy coefficient above **15,223**. The bounds allow changes of sign, an unmeasured low state and entanglement with an idle pump. They concern a specified weak expansion and an infinite tower of free modes.

## What is being counted?

Use the earlier angular average $d\mu=d\Omega/(2\pi^2)$ and free-vacuum normal ordering,

$$
 H_I(\eta)=\theta f(\eta)\int {:}\phi^4{:}\,d\mu,\qquad
 \phi=\sum_{n\ge1,i}Y_{ni}\frac{a_{ni} e^{-in\eta}+a^\dagger_{ni}e^{in\eta}}{\sqrt{2n}},
 \qquad \int f\,d\eta=1.
$$

The harmonics are real and orthonormal for $d\mu$. The area $\theta$ uses this vertex convention with no additional factorial. Take an initially empty sector $n\ge r$ and measure its free energy above vacuum and its population **after** switching off. Use $r=1$ for the full vacuum and $r=4$ for arbitrary normalized inputs confined to the first three levels. Any spectators are idle in the interaction picture. Assume the requisite low moments exist. At a single vertex, creating four quanta in the empty sector uses all four factors, leaving the rest of the state untouched. Projecting on exactly four in this sector removes interference with every other one-vertex process.

Write $P_r$ for the coefficient of $\theta^2$ in that event probability and $W_r$ for the coefficient in its **unconditional** energy contribution. Take the weak limit at fixed cutoffs first, including all one-vertex outputs at each retained level, then sum these nonnegative coefficients over levels. For $r=1$, $W_1$ is the free energy supplied by the external switch at this order. For $r=4$, $W_4$ lower-bounds the high-sector energy coefficient. Low levels can lose energy in other channels. No corresponding lower bound on the total change for an excited input follows here. Nor does this channel by itself destroy low-mode correlations.

## Exact spectrum

Let $\chi_n(\gamma)=\sin(n\gamma)/\sin\gamma$ with $\gamma$ the angular separation. The harmonic addition kernel is $n\chi_n$, normalized at coincidence to the degeneracy $n^2$. The invariant angular measure at one fixed point is $(2/\pi)\sin^2\gamma\,d\gamma$ so the $\chi_n$ are orthonormal. Pair products contain each $\chi_k$ once for $k=|a-b|+1,|a-b|+3,\ldots,a+b-1$ in $\chi_a\chi_b$, by the finite sine sum. Common intermediate indices force even total energy $2m$.

With $x=z^2$, summing the $4!$ vacuum contractions gives the squared matrix elements $C_r(m)$,

$$
 \sum_{m\ge1}C_r(m)x^m
 =4!\left\langle\left(\frac12\sum_{n\ge r}z^n\chi_n\right)^4\right\rangle
 =\frac32\sum_{k\ge1}x^{k+1} B_{r,k}(x)^2.
$$

For pair energy $a+b=k+1+2u$, $u\ge0$, one has $1+u\le a\le k+u$. Requiring $a,b\ge r$ gives

$$
 B_{r,k}(x)=\sum_{u\ge0}[k-2(r-1-u)_+]_+ x^u,\qquad [v]_+=\max(v,0).
$$

For $r=1$ this is $k/(1-x)$. For $r=4$ it is $(k-6)_+ +(k-4)_+x+(k-2)_+x^2+kx^3/(1-x)$. Summing the geometric series and its first two derivatives gives

$$
 G_1=\frac{3x^2(1+x)}{2(1-x)^5},\qquad
 G_4=\frac{3x^8(4+16x-19x^2-3x^3+4x^5)}{2(1-x)^5}.
$$

Thus

$$
 C_1(m)=\frac{m^2(m^2-1)}8,\qquad
 C_4(m)=\begin{cases}
 0 & m<8,\\
 6 & m=8,\\
 (m^4-145m^2)/8 +42m+324 & m\ge9 .
 \end{cases}
$$

For $F_m=\int f(\eta)e^{2im\eta}\,d\eta$ the observables are

$$
 P_r=\sum_{m\ge1} C_r(m)|F_m|^2,\qquad
 W_r=\sum_{m\ge1}2m C_r(m)|F_m|^2 .
$$

The extra factor $2m$ makes the energy test more restrictive. Extend the real shape by zero to a period of length $\pi$ containing its support of width $T<\pi$. The Fourier definition of periodic Sobolev spaces gives $P_r<\infty$ exactly for $f\in H^2$ and $W_r<\infty$ exactly for $f\in H^{5/2}$ since both spectra grow as $m^4/8$. These criteria apply to the four-particle contribution.

For instance the compact gate $f=(2/T)\cos^2(\pi\eta/T)$ on $|\eta|\le T/2$ gives $F_m=\pi^2\sin z/[z(\pi^2-z^2)]$ at $z=mT$ with removable limits. Its probability coefficient is finite. Its energy coefficient diverges logarithmically, since $\sum_{m\le K}\sin^2(mT)/m=\tfrac12\log K+O(1)$ by the bounded partial sums of $\cos(2mT)$. A sharp rectangular gate already fails the probability test. These are ultraviolet sensitivities in the assumed continuum switch.

## A duration bound that survives signed pulse shaping

Center an interval $I=[-T/2,T/2]$ containing the support. Replacing $f$ by its even part preserves area and can only decrease each $|F_m|^2$. It suffices to treat even $f$ with finite $P_4$. Then $f$ and $f'$ vanish at the endpoints and $h=f''$ has zero integral. Define zero-mean test functions on $I$,

$$
 L_0=\eta^2/2-T^2/24,\quad L_i=\cos(2i\eta)-v_i,\quad
 v_i=\operatorname{sinc}(iT),\quad \operatorname{sinc}(z)=\sin(z)/z,\quad v_0=1.
$$

Integration by parts gives $\langle h,L_0\rangle=1$ and $\langle h,L_i\rangle=-4i^2 F_i$ for integer $i\ge1$. Parseval on the period gives $16\sum_{m\ge1}m^4 |F_m|^2=(\pi/2)\|h\|^2$, with the norm in ordinary conformal time.

For $p=0,1$ respectively set $S_p=P_4,W_4$, $q_m=(2m)^p C_4(m)/m^4$, $M=96$, $c=q_M$, $d_i=1-q_i/c$ for $1\le i<M$. The ratio $C_4(m)/m^4$ increases from $m=8$ onward. Compare 8 and 9 directly and for $m\ge9$ the derivative has sign $145m^2/4-126m-1296>0$. Hence $d_i>0$ and replacing every high-frequency $q_m$ at $m\ge M$ by $c$ gives

$$
 S_p\ge\frac{\pi c}{32}\left(\|h\|^2-\frac2\pi\sum_{i=1}^{M-1}d_i\langle h,L_i\rangle^2\right).
$$

To prove $S_p>b$ form $G_{ij}=\langle L_i,L_j\rangle$ and a diagonal matrix $D_*$ with entries $\pi c/(32b)$ at zero and $\pi/(2d_i)$ otherwise. If $D_*-G$ is positive definite, the Gram matrix of $L_i/\sqrt{(D_*)_{ii}}$ has largest eigenvalue below one. Therefore $\sum_i\langle h,L_i\rangle^2/(D_*)_{ii}<\|h\|^2$ for nonzero $h$, which proves the claim. The entries are

$$
 G_{00}=T^5/720,\quad
 G_{0i}=\frac{T^3}{4}\left(\frac{v_i}3+\frac{\cos(iT)-v_i}{(iT)^2}\right),\quad
 G_{ij}=T\left(\frac{v_{i+j}+v_{|i-j|}}2-v_i v_j\right)\quad(i,j>0).
$$

The matrix size controls the lower estimate. The proof retains the entire spectral tail and gives no universal bound of this size for a finite cutoff. With finitely many frequencies a signed shape can even null them by projecting a constant away from their span on $I$, then renormalizing.

## Results and scope

The [clock](../HDBLAST_PROBE_20261229/clock.md) gives less than 0.51 remaining from $R=4$ on the inherited expanding branch with tension $9/8$ and nonnegative density above tension and interior mass. A preceding release of duration 0.15 leaves less than 0.36. The more restrictive 0.35047 uses the auxiliary radiation continuation. A later observation would consume additional time.

| Maximum duration | Strict lower $P_4$ | Strict lower $W_4$ | Example $P_4$ | Example $W_4$ |
|---:|---:|---:|---:|---:|
| 0.36 | 388 | 15,223 | 569.47 | 18,070 |
| 0.35047 | 471 | 18,748 | 696.36 | 22,348 |
| 0.30 | 1,390 | 60,043 | 2,110.76 | 73,466 |
| 0.15 | 88,736 | 6,073,278 | 138,852 | 8,247,300 |

The examples use the full listed duration and $f=140u^3(1-u)^3/T$ with $u=1/2+\eta/T$ inside $I$, zero outside. The table rounds the examples. The CSV encloses each value. All entries multiply **area squared** in the weak expansion. They do not give a finite-area probability or a universal upper limit on the area. A large leading term warns that a truncated series may fail.

The switch is external. A physical wall thickness, a dispersive form factor, a dynamical source with a finite energy budget or a change of spectrum can alter these conclusions. A useful next test is to derive that frequency dependence from the wall and track its energy loss together with the high-sector gain. A positive outgoing occupation alone gives no evidence of relaxation, plasma formation or a cosmological origin.

## Reproduction and rounding

Run `python3 -IB uv.py` in this directory to verify [uv.csv](uv.csv) or append `--write` to regenerate it. The standard-library script counts common intermediate spins for every ordered quartet through total energy 64 independently of the closed forms. It checks all fourteen matrix inequalities and seven example pulses using rational and integer operations.

* Machin's identity with alternating arctangent series brackets $\pi$. Use its lower endpoint for the diagonal. Taylor polynomials through degree 50 for the sine and cosine of $T$ have errors below $1/D$ where $D=10^{50}$. Flooring each component at scale $D$ gives complex error below $3/D$. Repeated complex multiplication with flooring gives error at most $10m/D$ through $m=20{,}000$ by induction, using a multiplier norm at most $1+3/D$ and rounding error below $2/D$ per step.
* For Gram entries $m\le190$, $iT\ge0.1$ for $i>0$. Substitution in the displayed formulas bounds the entry error below $10^{-40}$. Floor the matrix at scale $Q=10^{20}$ and subtract $2M$ from the scaled diagonal to dominate the rounding error in operator norm. At each positive pivot floor the Schur complement and subtract its new dimension from the diagonal for the same reason. Success certifies strict positivity.
* The example transform is $105[(15-6z^2)\sin z+(z^3-15z)\cos z]/z^7$ for $z=mT$. The phase errors above contribute less than $1/Q$ for $z\ge0.1$. Floor at scale $Q$ and enclose by two units on either side. For $z\ge10$ the triangle inequality gives $|F_m|\le210/z^4$. Since $C_r\le m^4/8$, the omitted tails above $K=20{,}000$ are at most $210^2/(24 T^8 K^3)$ for probability and $210^2/(16 T^8 K^2)$ for energy by the integral test.
* As an independent check on normalization and the transform, the full-vacuum probability enclosure must contain the real-time Parseval evaluation $P_1=(\pi/256)\int[(f'')^2-4(f')^2]d\eta$ computed by polynomial integration.

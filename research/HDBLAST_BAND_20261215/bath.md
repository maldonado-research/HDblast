# What a spin flip leaves in the environment

[Study](README.md) · [Reproduction checks](bath.py)

A local environment can carry amplitude away to arbitrarily large distances in its internal coordinate. Even so, the chance of returning to its initial state can **increase** with the delay between two spin flips. The effect survives an infinite chain. In one pulse tested below, keeping only the dressed ground states even reverses the predicted sign of the scattering effect.

## The dressed doublet

Each cell has one half-line Hilbert space with basis $|0\rangle,|1\rangle,\ldots$. This is a single channel, with no assumption of thermal equilibrium or a many-particle heat capacity. For spin $Z$ eigenvalue $z=\pm1$, the environment Hamiltonian $H_z$ has diagonal $(0,\Omega,\Omega,\ldots)$ and real nearest-neighbor bonds $(z\lambda,b,b,\ldots)$ with $b,\lambda>0$ and $\Omega>2b$. The interaction stays on. Write $P=|0\rangle\langle0|$ and $R=2P-I$. Then $H_-=RH_+R$.

Outside the band $[\Omega-2b,\Omega+2b]$, a normalizable mode must have a geometric tail. Matching sites zero and one gives

$$
g_z(0)=\sqrt{w},\qquad g_z(n)=z\sqrt{w}\,(\lambda/b)q^n\quad(n\ge1),\qquad
w^{-1}=1+\frac{\lambda^2q^2}{b^2(1-q^2)},
$$

$$
E=\lambda^2q/b=\Omega+b(q+q^{-1}),\qquad
q_g=\frac{-2b}{\Omega+\sqrt{\Omega^2+4(\lambda^2-b^2)}} .
$$

The negative root gives the unique ground mode for each spin. The quadratic $(\lambda^2-b^2)q^2-b\Omega q-b^2=0$ has another root in $(0,1)$ only if $\lambda^2>b\Omega+2b^2$. That root gives a second, upper bound state. At equality $q=1$ fails normalization. Inside the band and at its edges, oscillatory or affine tail solutions cannot be square summable.

From here on take $b=\lambda=1$. Then $q_g=E_g=-1/\Omega$, $w=1-\Omega^{-2}$ and there is no excited bound state. The initial mixture gives equal weights to $|z\rangle|g_z\rangle$. Its spin marginal is $I/2$. Conjugation by the controlled reflection $W=|+\rangle\langle+|\otimes I+|-\rangle\langle-|\otimes R$ leaves the environment in $g=g_+$ in both branches and gives the same $H_+$ for both. Every transverse conversion $U_f$ becomes $U_f\otimes R$, while redirection remains unchanged. Hence projection onto the dressed doublet replaces each $U_f$ by $mU_f$, where

$$
m=\langle g_+|g_-\rangle=2w-1=1-2/\Omega^2.
$$

## A two-flip test

Apply a sudden spin flip, wait $t$ with no particle reactions, then flip back. The first flip leaves probability $m^2$ in the new conditional ground state. Its mean excitation energy is $-4w E_g$ by the change of sign of the first bond. At $\Omega=3$ these values are $49/81$ and $32/27$. This energy belongs to the external flip test. The work during a coherent reaction pulse requires a separate calculation.

Let $G(t)=\langle0|e^{-iH_+t}|0\rangle$. The return amplitude relative to the unflipped history is identical in both branches,

$$
C(t)=\langle g|e^{-i(H_- -E_g)t}|g\rangle
=1-4w+4w e^{iE_gt}G(t).
$$

An interference experiment with a control could recover the complex amplitude. The return probability is $|C(t)|^2$. This is a comparison of histories, independent of any initial spin coherence.

For complex energy $\xi$ in the upper half-plane, the free tail endpoint resolvent satisfies $r=1/(\xi-\Omega-r)$ with $r\sim1/\xi$. The full endpoint resolvent is $1/(\xi-r)$. On the band $E(k)=\Omega+2\cos k$, $0<k<\pi$, the boundary value of $r$ is $e^{-ik}$. Taking minus the imaginary part of the full resolvent divided by $\pi$ and changing variables gives

$$
d\mu(k)=\frac{2\sin^2 k\,dk}{\pi(\Omega^2+2\Omega\cos k+1)},\qquad
G(t)=w e^{-iE_gt}+\int_0^\pi e^{-iE(k)t}\,d\mu(k).
$$

The mass of this continuous part is $1-w$. Equivalently, eliminating the tail gives $G(0)=1$ and

$$
G'(t)=-\int_0^t e^{-i\Omega u}\frac{J_1(2u)}{u}\,G(t-u)\,du.
$$

The kernel follows by integrating the free tail modes with endpoint weight $2\sin^2 k/\pi$. Its value at zero is one.

The two-flip amplitude is $m^2+4w\int e^{-i(E-E_g)t}d\mu$. The energy density vanishes as the square root at both band edges, so the integral is $O(t^{-3/2})$ by endpoint stationary phase in $k$. Thus $|C|^2\to m^4$. Exact return to one at any positive delay is impossible because the continuum phases cannot all agree. The approach to the limit is nonmonotone. At $\Omega=3$,

$$
|C(1)|^2\simeq0.147142793430<0.148,\qquad
|C(11/4)|^2\simeq0.432401194175>0.432 .
$$

Any nonincreasing return law, including a single exponential relaxation to a plateau, misses at least one value by more than $0.142$. This test does not exclude Markov models with additional dynamical variables.

The inequalities use exact integer moments of $Q=3(H_+-E_g)$ at site zero. Each multiplication expands finite support by at most one site. The degree-95 exponential remainder bounds the amplitude error by $\epsilon=4w(16t/3)^{96}/96!$ since $\|Q\|\le16$. The probability error is at most $\epsilon(2+\epsilon)<10^{-29}$ before display rounding at both delays.

## From one calibration to many flips

In this model the **complex** function $C$ and the weight $w$ fix every environment overlap for histories of sudden flips. Write $L(t)=e^{iE_gt}G(t)=1+(C(t)-1)/(4w)$ and $R(t)=e^{iH_+t}R e^{-iH_+t}$. Then

$$
\langle g|R(t_n)\cdots R(t_1)|g\rangle
=(-1)^n+\sum_{j=1}^n (-1)^{n-j}2^j w
\sum_{i_1<\cdots<i_j}\prod_{a=1}^{j-1} L(t_{i_{a+1}}-t_{i_a}).
$$

Expand each reflection as twice a rank-one projector minus identity. The endpoints of each selected string supply $w$ and ground-state phases, and successive projectors supply the intervening endpoint propagators. Indices follow operator order, so the times can include both forward and backward paths. An empty product is one. The rank-one form of the reflection is essential to this reduction.

For the isolated cell starting with two donors, fix the initial spin to $+$. Conversion parity then fixes the spin at every configuration. Order the configurations as neither converted, first only, second only, both, redirected. Write $V$ for the Hermitian conversion matrix with forward entries $V_{10}=V_{32}=1$, $V_{20}=V_{31}^*=s+i\sqrt{1-s^2}$. The conjugate branch gives the same total conversion by interchanging the two single-conversion states and rephasing them. Let $D$ have diagonal $-\delta(0,1,1,2,2)$ and $D_{34}=D_{43}=\ell$. With $A=D-V$, the pulse Hamiltonian up to a constant is $H_+\otimes I+I\otimes A+2P\otimes V$. For initial state $g\otimes\phi$, Duhamel's formula closes on just the five boundary amplitudes $f(t)=\langle0|\Psi(t)\rangle$,

$$
f(t)=\sqrt{w}e^{-iE_gt}e^{-iAt}\phi
-2i\int_0^t G(t-u)e^{-iA(t-u)}V f(u)\,du.
$$

The full state follows from the same expression with $\sqrt w$ replaced by $g$ and $G(t-u)$ by $e^{-iH_+(t-u)}|0\rangle$, taking tensor products with the particle vectors.

## A failure of ground-state projection

Compare the scattering-on minus scattering-off change in the mean number of converted families divided by two, with both donors present and no intercell hopping. At $T=9.7$, $\delta=0,1/8$, both models give a positive sign for $s=3/4$ and a negative sign for $s=1/4$ at both $\Omega=3,8$. At $T=11.7,\ \delta=3/2$ the results are

| $\Omega$ | $s$ | Full channel | Projection $D+mV$ |
|---:|---:|---:|---:|
| 3 | 3/4 | **+0.068823** | **−0.040666** |
| 3 | 1/4 | +0.167342 | +0.032942 |
| 8 | 3/4 | −0.098268 | −0.071819 |
| 8 | 1/4 | +0.116856 | +0.118474 |

For the first row, rotate the single-conversion states so the columns coupling to neither and both become $\sqrt2(1,0)$ and $\sqrt2(s,\sqrt{1-s^2})$. Their Gram matrix fixes this rotation up to basis conventions. Write the physical vector as $Sx$ with $S=\mathrm{diag}(1,\sqrt2,\sqrt{14},1,1)$. The matrix $36S^{-1}(D+mV)S$ is integer. [The checks](bath.py) use integer Horner evaluation through degree 223. In physical coordinates $\|D+mV\|\le3+1+2=6$, so the state error is bounded by $\eta=(6T)^{224}/224!$. The contrast error is at most $2\eta(2+\eta)$. This encloses the projected contrast strictly between $-0.040666$ and $-0.040665$. See the [study](README.md) for the full-channel bounds.

The table shows rounded numerical comparisons. The script checks all twelve contrasts using 57 and 81 chain states, the continuum formula against 257 states, a six-flip overlap in nonchronological order, and the boundary equation at $T=9.7$. The largest change in the contrasts on enlarging the chain was below $10^{-11}$ in the test run. These floating-point checks diagnose numerical stability. Only the explicitly bounded calculations certify inequalities.

## How accurate must a calibration be?

For this isolated cell compare two unitary environments with the same rank-one reflection form, the same $w>0$, and identical particle dynamics and preparation. Each environment starts in its own ground mode. Shift each ground energy to zero. If $\sup_{0\le t\le T}|C_1(t)-C_0(t)|\le\epsilon$, the change in the scattering contrast obeys

$$
\boxed{|\Delta_1-\Delta_0|\le 2\|V\|^2 T^2\epsilon/w},\qquad \|V\|^2=2+2s\quad(0\le s\le1).
$$

The norm follows from the two-column Gram matrix above. In the sign-reversal example, a uniform complex error of $5\times10^{-5}$ changes the full contrast by at most $0.05391$, less than its positive margin. This is a sufficient accuracy, and it requires control between samples as well as at them.

**Proof.** Fix one scattering setting. Center the converted-fraction observable to $M$ with $\|M\|=1/2$, set $M_t=e^{iA(T-t)}Me^{-iA(T-t)}$, and denote each full propagator by $U_j(t)$. Let $B_j(t)=\langle0|U_j(t)|0\rangle$, $d=f_1-f_0$, and $\delta L=L_1-L_0$. Subtract the boundary equations using environment $j$ as the reference. Duhamel's formula resums the response to the inhomogeneous term $r_j$,

$$
r_j(t)=-2i\int_0^t \delta L(t-u)e^{-iA(t-u)} V f_{1-j}(u)\,du,\qquad
d(t)=r_j(t)-2i\int_0^t B_j(t-u)V r_j(u)\,du.
$$

Indeed $B_j$ solves the same boundary equation with free term $L_j(t)e^{-iAt}$, so substitution verifies the identity. Write $h_j(t)=i[V,M_t]f_j(t)$. Differentiating $\langle\Psi_j(t)|I\otimes M_t|\Psi_j(t)\rangle$ gives $2\langle f_j(t)|h_j(t)\rangle$. The difference of final means is therefore $2\,\mathrm{Re}\sum_j\int_0^T\langle h_j|d\rangle\,dt$. In each summand substitute its own expression for $d$ and interchange the integrals. The coefficient paired with $r_j(u)$ becomes

$$
h_j(u)+2iV\int_u^T B_j(u-t)h_j(t)\,dt
=i\left[V y_j(u)-M_u V f_j(u)\right],
\quad y_j(u)=\langle0|U_j(u-T)(I\otimes M)|\Psi_j(T)\rangle.
$$

This equality follows by integrating the derivative of $\langle0|U_j(u-t)(I\otimes M_t)|\Psi_j(t)\rangle$ from $u$ to $T$. Unitarity bounds $\|y_j\|\le1/2$ and $\|f_j\|\le1$. The coefficient thus has norm at most $\|V\|$, while $\|r_j(t)\|\le 2\|V\|t\epsilon/(4w)$. Integrating and adding the two scattering settings proves the bound. The script checks the integral identity separately for two auxiliary two-level environments with gaps $3$ and $3.00001$ and weight $8/9$.

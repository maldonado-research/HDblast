# A finite exchange cannot fully restore even counts in the tested states

[Overview](README.md) · [Exchange Hamiltonian](scattering.md) · [Sector weights](sectors.csv) · [Projection](finite.py) · [Bound check](scattering.py)

The [onset calculation](scattering.md) is a small-area expansion. Here a set of three-state subspaces gives an exact bound at **any** area in that same single-channel model. With positive weights in just two of them the first oscillator cannot have strictly even counts again at any nonzero area. This result allows arbitrarily close returns. It gives no irreversible relaxation law.

## Closed subspaces

Measure energy in units of the lowest conformal frequency. Write $N=t_1+t_2+t_3$ for total particle number and $E=t_1+2t_2+3t_3$ for free field energy. Both commute with the proposed interaction $V=A+A^\dagger$. Restrict to even $N\ge4$ and $E=N+4$. Then $t_2+2t_3=4$ so the possible occupation triples are

$$
 (N-4,4,0),\quad(N-3,2,1),\quad(N-2,0,2).
$$

Use $S_2=\sum_i b_i^2$, $S_3=\sum_\alpha c_\alpha^2$ and the nine traceless pairs $B_\alpha$ of the [exchange model](scattering.md). Suppress the normalized first-mode number ket at the appropriate occupation in each term. The following three field vectors are orthonormal,

$$
 |P\rangle=\frac{(S_2^\dagger)^2}{\sqrt{192}}|0\rangle,\quad
 |M\rangle=\frac{\sum_\alpha c_\alpha^\dagger B_\alpha^\dagger}{\sqrt{18}}|0\rangle,\quad
 |Q\rangle=\frac{S_3^\dagger}{\sqrt{18}}|0\rangle .
$$

The initial field has separate rotation symmetry at each level and is supported on pair singlets. Only $P,Q$ are populated in this sector. The middle state has odd $t_1$. The identities

$$
 B_\alpha(S_2^\dagger)^2|0\rangle=8B_\alpha^\dagger|0\rangle,\quad
 c_\alpha S_3^\dagger|0\rangle=2c_\alpha^\dagger|0\rangle,\quad
 B_\alpha B_\beta^\dagger|0\rangle=2\delta_{\alpha\beta}|0\rangle,\quad
 \sum_\alpha(B_\alpha^\dagger)^2=\tfrac34(S_2^\dagger)^2
$$

follow from oscillator commutators and the traceless projector. They give closure including the reverse couplings,

$$
 V_N=\begin{pmatrix}0&f&0\\ f&0&g\\0&g&0\end{pmatrix},
 \qquad f=\sqrt{6(N-3)},\quad g=2\sqrt{N-2},\quad \omega_N^2=f^2+g^2=10N-26.
$$

Here $g$ labels a matrix element and is unrelated to the pump coupling switched off earlier.

## A lower bound without a short-time approximation

Let $x_N,y_N$ be the **unnormalized** pump vectors accompanying $P,Q$. Any purifying degrees of freedom can be included in them. Since $V_N^3=\omega_N^2 V_N$, the middle amplitude after area $\theta=\int\kappa\,d\eta$ is $-i\sin(\omega_N\theta)(f x_N+g y_N)/\omega_N$. Sectors at different $N,E$ contribute nonnegative probabilities without cross terms. For any subset of these even $N$,

$$
 \Pr(t_1\ {\rm odd})\ge
 \sum_N w_N\sin^2(\omega_N\theta),\qquad
 w_N=\frac{f^2\|x_N\|^2+g^2\|y_N\|^2+2fg\operatorname{Re}\langle x_N,y_N\rangle}{\omega_N^2}.
$$

The [table](sectors.csv) stores the squared norms **pp**, **qq**, real overlap **c**, weight **amp** and weight **deph** after independent level phases erase the overlap. Ordinary free evolution cannot do this because both endpoints have the same energy.

**No exact return.** The recorded weights $w_4,w_6$ are positive for all twelve preparations. To make both sine terms zero at nonzero area, the ratio $\omega_4/\omega_6=\sqrt{7/17}$ would have to be rational. Thus the total odd probability is strictly positive for every nonzero area. A drive with positive and negative parts can return to zero net area. Also, simultaneous rational approximation makes the finite sum arbitrarily small at large areas. There is no positive uniform floor from this argument. The result requires the specific interaction, the initial support and nonzero projections. Other channels can change it.

## A numerical example

Take area $\theta=0.15$, chosen only for illustration. It is **independent** of the release duration $T=0.15$. A physical coupling that produces a given area in the available time has not been derived. Summing just the nine sectors $N=4,6,\ldots,20$ gives the following lower bounds, rounded down, conditional on the projected inputs.

| Grid | Centered | Offset | Switch alone |
|---|---:|---:|---:|
| three | 2.2906% | 2.6346% | 2.5513% |
| adapt | 2.4223% | 2.6142% | 2.5606% |
| large | 2.4344% | 2.6243% | 2.5568% |
| full | 2.4372% | 2.6193% | 2.5567% |

These are separate lower bounds. They do not order the three total odd probabilities or distinguish the pulse from the control. The control itself departs from even counts when this interaction acts. Extrapolating the full offset onset coefficient $209.59$ by multiplying by $0.15^2$ would give a number greater than one, outside the validity of the expansion.

## Projection and verification

Project the post-release reference radial states onto physical frequency $n$ without cutting the free state off at the reference dimension. In dimension $d=n^2$ the normalized radial wavefunctions are proportional to $(-1)^j L_j^{d/2-1}(\nu r^2)\exp(-\nu r^2/2)$ for basis frequency $\nu$. The code evaluates the overlaps with generalized Gauss–Laguerre quadrature at variable $(n+\nu)r^2/2$. The quadrature order integrates the resulting polynomial products exactly in exact arithmetic. A second calculation expands the physical vacuum as a squeezed radial state and repeatedly applies the physical pair creation operator with 50-digit decimal arithmetic. It starts with enough extra reference states for every lowering operation. The two overlap matrices agree within absolute plus relative tolerances of $10^{-12}$ each. The closed evolution is also checked against a numerical matrix exponential at four areas.

The standard check treats the supplied decimal norms and overlaps as inputs. It verifies positivity, Cauchy–Schwarz and the weights. For the example, it rounds $\sqrt{f^2g^2}$ in the direction giving a lower contribution and uses the degree-32 upper Taylor polynomial for $\cos(2\omega_N\theta)$ in $\sin^2(\omega_N\theta)=(1-\cos(2\omega_N\theta))/2$. The omitted alternating terms decrease in magnitude since $(2\omega_N\theta)^2<16$. This bounds evaluation error on these decimals. It does not certify the true continuum state or the accuracy of the projected launch.

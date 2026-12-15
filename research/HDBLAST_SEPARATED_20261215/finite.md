# Two slabs at a fixed gap

[Overview](README.md) · [Exact count](six.md) · [Numerical solver](two.py) · [Absorber test](absorb_pair.md)

## Positive excitation at every finite separation

Let $d\ge0$. The gap is the distance between the two nearest faces, so contact at $d=0$ still means two consecutive intervals of positive length with different active bits. Values at their common endpoint are immaterial. Use the [two-bit Hamiltonian](distance.md) with one chain. In the spatial tail problem the interaction is $-U_d$, with

$$
U_d=\chi_A X_A+\chi_B X_B,\qquad D_d=T-N/8-U_d .
$$

The [single-region excitation argument](../HDBLAST_PARTITION_20261215/selection.md) extends to the compact union of intervals. Here are the changes needed for that argument.

* The intervals have disjoint interiors, so $\|U_d\|=1$. A trial state on the first interval can have the second bit **converted**, even though the incoming state has both bits unconverted. Use the minimizing internal vector in that sector times the first Dirichlet sine. This proves
$$
-5/4\le\beta_1(d)\le-(3+\sqrt{257})/16+\pi^2/(20L^2)<-1.18 .
$$
Thus for every $E$ in $[4.98,5.02]$, the chain energy $E-\beta_1(d)$ lies strictly in its band. The trial state certifies a level. It does not specify how the input reaches the level.
* The ground vector $y$ can be taken componentwise nonnegative. Each component is the convolution of its nonnegative forcing with the strictly positive whole-line kernel of $(T-n/8-\beta_1)^{-1}$. Any nonzero component must therefore be positive everywhere. Both flips act on intervals of positive length. The graph of the two bits is connected, so all components are strictly positive, including $y_{10}(0)$.
* Write $J_0$ for the chain endpoint projection and restrict spatial inner products involving $U_d$ to the two intervals. At $z=-r$, the incident field is $e^{-\sqrt{20r}x}g\otimes e_{00}$. The norm of the resolvent correction on those intervals is $O(r^{-1}(20r)^{-1/4})$. In $\sqrt{20r}\langle y,2U_dJ_0\Psi_{-r}\rangle$ the direct contribution of the second interval is exponentially small. The limit is $2\sqrt w\,y_{10}(0)>0$. The [continuation and flux argument](distance.md) now rules out zero guided probability except possibly on a null set of energies. The free reflected $10$ amplitude also has the same nonzero leading term as in the one-donor argument, from the left face of A.

Hence every normalized incoming packet of the stated kind has guided probability strictly between zero and one at every finite gap. With either donor absent, remove its bit and flip. Translation of the remaining one-donor problem preserves its zero guided probability in this window. This proves a joint dependence across two regions in this model. It does not show how likely the event is, nor does strict positivity at finite distances imply strict positivity of the [limit](distance.md).

## Matching the spatial field across the gap

For a spectral argument $z$, let $G(z)$ be the inverse spatial form on A with outgoing boundary conditions at both ends, **before** the second interval is attached. Let $B$ evaluate the field at the right face of A and $A_0$ at the left. The [Legendre construction](../HDBLAST_PARTITION_20261215/numerics.md) applies with four occupations, the interior matrix $-X_A-N/8$, and the two face terms. Put

$$
Q=\operatorname{diag}\sqrt{20(z+n/8)},\qquad
Y=G B^T(-2iQ/20),\qquad r=BY-I .
$$

An incoming plane vector from the right produces the interior field $Y$ times that vector and reflects with matrix $r$. In the combined reflection and swap sector $\eta=\pm1$, the right incoming vector equals $Z_\eta=\eta e^{iQd}S$ times the right outgoing vector, where $S$ swaps the bits. For a general interior forcing $u$, the right outgoing vector equals $BG u+r a$ for right input $a$. Solving $a=Z_\eta(BG u+r a)$ gives the exact sector formula in the chosen spatial basis,

$$
G_\eta=G+Y(I-Z_\eta r)^{-1}Z_\eta BG .
$$

This works at contact without dividing by a vanishing gap length. On the real free component set $z=E$. On the deformed contour set $z=E-65/8-2\cos k$. Retain the entire second term in both cases. For the comparison column only, discard it on the contour while still applying it on the free component. This simulates exchanges exclusively through freely propagating ground waves. It does **not** suppress the continuum within either slab.

The half-line chain has endpoint ground weight $w=63/64$. Integrate $G_\eta$ over the [deformed endpoint continuum](../HDBLAST_OUTGOING_20261215/method.md) to obtain $G_{\eta,c}$. This calculation uses the full integral directly. For each $\eta$ use unit left incidence with its symmetry partner on the right. Put $u=A_0^T(-2ik_0/20)e_{00}$, $k_0=\sqrt{20E}$, and solve

$$
f_\eta=\sqrt w G_\eta(E)u-(wG_\eta(E)+G_{\eta,c})j_\eta,\qquad
j_\eta=2X_A f_\eta,\qquad
a_\eta=A_0 G_\eta(E)(u-\sqrt w j_\eta).
$$

The left-only reflected and transmitted vectors are $(a_++a_-)/2-e_{00}$ and $S(a_+-a_-)/2$. Multiply each component's squared amplitude by $\sqrt{1+n/(8E)}$. The guided probability is also calculated directly,

$$
P=\frac{20}{2k_0}\sum_{\eta=\pm1}\operatorname{Im}
(j_\eta^\dagger G_{\eta,c} j_\eta).
$$

The factor $1/2$ follows from the two halves of each parity mode and the squared incident decomposition factor $1/4$. Check the equality to one minus reflected and transmitted probability. Using the current here avoids relying on a subtraction of nearly equal quantities.

## Numerical controls

[The packet program](two.py) uses $n$ spatial functions per occupation on A. For Gauss–Legendre integration on $0<u<\pi$, $k=u+i\alpha\sin u$. A second Gauss rule averages uniformly over $E\in[4.999,5.001]$. The tuples $(n,\text{contour order},\alpha,\text{energy order})$ are $(78,56,0.63,8)$, $(90,82,0.80,12)$ and $(98,102,0.48,18)$. The [exact count](six.md) ensures neither packet edge nor any energy in between is a chain opening. Absolute changes in guided probability against the last grid were below $3.4\times10^{-12}$ and $1.0\times10^{-14}$ respectively in the reference run. Grids change several parameters simultaneously.

The [replay](verify.py) also evaluates the comparison column from the [isolated slab matrices](cascade.md) using the actual free phases at each of the ten distances. This agrees within $10^{-15}$ in absolute probability. A [finite absorbing chain](absorb_pair.md) tests the full result at $E=5$ and five distances using a separate spatial solver and the absorbed norm. These checks do not provide a rigorous truncation error, a convergence distance, or a direct measurement of phase coherence.

# A guaranteed interval of expansion in the radiation fluid model

A late snapshot with almost all the energy in radiation could still be misleading. The stored amplitude can return energy to the scalar and the scalar potential need not dilute as fast as radiation. Here is a sufficient condition that controls both, including the power lost to the bulk. It extends the [earlier late comparison](../HDBLAST_PULSE_STORAGE_20261212/late/) to a finite response. The conditions below are local to the expanding branch. They do not assume that a given pulse reaches it.

## Statement

Use [the same homogeneous post-pulse system](theory.md) with no further incident waves, the [stated scalar potential and port](../HDBLAST_RETURN_FEEDBACK_20261212/post/check.py), and either constant $\lambda\ge1$ or the instantaneous control. Assume a regular state on the junction constraint with

$$
\ln a_0\ge68.36,\quad 0<H_0<0.0002,\quad \phi_0>3,
\quad 0<\mu_0/a_0^4\le 2\times10^{-25},
$$

$$
1.35\times10^{-8}<r_0\le e_0<1.5\times10^{-8},\qquad
W_0=e_0-r_0\le 3.1\times10^{-5}r_0 .
$$

Subscript zero here denotes this late state. Under continued validity of these laws, the radius increases by **at least 57.3 more e-folds**. Throughout these e-folds

$$
0.99< H^2/(2r)<1.00007,\qquad
0\le W/r<0.000064,\qquad
1\le a^4r/(a_0^4 r_0)<1.000078 .
$$

An e-fold means a factor of $\exp(1)$ in the radius. This conditional interval is radiation dominated, with no claim that the matter thermalizes. New sectors, changes in the fluid equation of state or incoming power could invalidate the continuation.

## Controlling the remaining scalar and stored energy

Temporarily assume $0<H\le0.0002$ and $\phi>3$. Total density cannot increase during expansion. The potential at 3 exceeds $4\times10^{-5}$ so the field cannot reach 3. On this branch $m=0.05$, $\phi_*=0.001215+\sqrt{2(0.01272)/m^2}$ and $V=m^2(\phi-\phi_*)^2/2$. Put $b_2=b(\phi)^2\le10^{-16}$ by the port formula. For $g=\sqrt{\lambda}$ define

$$
y=(m(\phi-\phi_*),u,x)^T,\quad
\dot y=A y,\quad
A=\begin{pmatrix}
0&m&0\\
-m&-3H-b_2&-g\\
0&g&-\lambda-2H
\end{pmatrix},\quad
P=\begin{pmatrix}
1.8&c&-c/g\\
c&1&-c/g\\
-c/g&-c/g&1
\end{pmatrix},\quad c=0.04 .
$$

For the instantaneous control delete the third row and column in both matrices and subtract one from $A_{22}$ (one-based indices). Then $W=|y|^2/2$ and in both cases

$$
0.92 I\le P\le 1.88 I,\qquad A^TP+PA+4HP\le-0.001 I.
$$

The first follows by row sums. For the second add $0.001 I$ on the left and apply the same diagonal scaling $D=\operatorname{diag}(1,1,1/(2g))$ on both sides of the resulting matrix. Use the identity scaling for the control. The scaled entries are affine in each of $H,b_2,1/\lambda$ separately. [late.py](late.py) checks all box vertices using rational arithmetic, including $1/\lambda=0$ by continuity. Each negative diagonal exceeds the sum of its off-diagonal magnitudes in absolute value by at least $7/12500$. Convex interpolation proves the claim throughout the box. The rate is constant, so $P$ has no time derivative.

Consequently

$$
\frac{d}{dt}(a^4 y^TPy)\le -0.001 a^4|y|^2,\qquad
I_* =\int_{t_0}^t a^4 |y|^2 dt'\le 3760 a_0^4 W_0 .
$$

Since $a^4r$ cannot decrease, $W/r\le(1.88/0.92)W_0/r_0$. For $q=\dot r+4Hr$ the balance $(a^4W)^{\cdot}=a^4[4HV-Hu^2-L-q]$ gives

$$
a^4r-a_0^4r_0\le a_0^4 W_0+0.0004 I_*\le 2.504 a_0^4 W_0 .
$$

Thus even allowing for continued heating, the [curvature calculation's](scales.md) $a r^{1/4}$ can grow by less than 0.002% in this interval. This does not constrain a separate late entropy source.

## Closing the expansion estimate

From $L=b_2u^2$ and the gap equation,
$\mu\le\mu_0+2(1+e_0)10^{-16}I_*$. Hence $\mu/(a^4r)<4\times10^{-17}$. The receiver stays exterior. The junction gives $H^2\le e_0(2+e_0+4\times10^{-17})<(0.0002)^2$ and the stated upper ratio. At $N=\ln(a/a_0)\le57.3$ the only negative contribution to $H^2/(2r)$ obeys

$$
\frac{1}{2a^2r}\le\frac{e^{2N}}{2a_0^2r_0}<0.01 .
$$

A positive Taylor sum for the exponential verifies this last inequality. The expansion rate stays positive, bounded below by $\sqrt{1.98 r_0}\exp(-2N)$. No temporary bound can fail first. The smooth receiver equations have bounded states and a finite time to reach any radius in this interval.

[late.py](late.py) also checks the input conditions on the saved late states. Those tests use numerical values. The proof supplies no error enclosure of the preceding simulation.
